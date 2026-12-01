# ============================================================
# Cross-ancestry Stouffer meta-analysis of within-family MR (IVW)
# ------------------------------------------------------------
# Mirrors the within-sibling PRS Stouffer meta (within_script_per_ancestry.R):
#   - weight_stouffer = sqrt(n_fam)
#   - z_meta = sum(w_z * Z) / sqrt(sum(w_z^2))
#   - two-sided p, BH q across traits
#   - "estimable in all available ancestries" rule
#   - descriptive weighted effect + no-CI caveat
#
# Two faithful adaptations to the MR output:
#   (1) TwoSampleMR mr() does NOT emit a Z ("statistic"); we compute
#       statistic = b / se on the IVW rows.
#   (2) The SNP-outcome model is a linear probability model (feols, ASD 0/1),
#       so the IVW estimate is on the RISK-DIFFERENCE scale, not log-odds.
#       We therefore report a descriptive weighted BETA, NOT exp(beta)/OR
#       (unlike the logistic PRS meta, where exp(beta) was a valid OR).
# ============================================================

library(data.table)
library(dplyr)
library(readr)

base_dir <- "/Users/asgelz01/Downloads"
mr_dir   <- file.path(base_dir, "mr_results")
in_path  <- file.path(mr_dir, "mr_results_all_traits_combined.tsv")

# ------------------------------------------------------------
# CONFIG 1 — family counts for the sqrt(n_fam) Stouffer weight
# ------------------------------------------------------------
# The MR results table does not carry n_fam. To match the PRS within-family
# Stouffer (weight = sqrt(n_fam)), supply the sibling-family count per ancestry.
# These are the discordant full-sibling family counts from the within-family
# PRS run (n_fam = uniqueN(family_pair)); they are constant across traits within
# an ancestry, so an ancestry-level vector reproduces the PRS weighting exactly.
# NOTE: the MR within-family SNP-outcome sample is defined per SNP (>=2 genotyped
# sibs, non-zero within-family variance) rather than as the single discordant
# subset, so reusing these is a close proxy; the ancestry ordering (EUR >> AMR >
# AFR) is what drives the relative Stouffer weights.
n_fam_by_ancestry <- c(
  EUR = 4811,       # from within-family run log
  AFR = 155,        # from within-family run log
  AMR = 548         # from within-family run (paper-ready AMR table)
)

# Optional override: a per-trait x ancestry family-count TSV with columns
# trait, ancestry, n_fam. If set and present, it overrides the vector above.
nfam_file <- NA_character_   # e.g. file.path(mr_dir, "mr_nfam_by_trait_ancestry.tsv")

# ------------------------------------------------------------
# CONFIG 2 — pooling rule
# ------------------------------------------------------------
# TRUE  = pool a trait only if estimable in ALL available ancestries (matches
#         the PRS meta). MR drops more thin cells (<2 SNPs), so more traits may
#         fall out under this rule.
# FALSE = subset pooling: pool over whatever ancestries each trait has.
require_all_ancestries <- TRUE

trait_map <- c(
  BW = "Birth weight", GD = "Gestational diabetes", MG = "Meningitis",
  PB = "Gestational duration", Rubella = "Rubella",
  TBI = "Traumatic brain injury"
)

# ---- formatting helpers (same as the PRS script) ----
num2  <- function(x, d = 2, na = "") ifelse(is.na(x), na, formatC(x, format = "f", digits = d))
p_fmt <- function(p, na = "") ifelse(is.na(p), na,
           ifelse(p < 1e-4, formatC(p, format = "e", digits = 2),
                             formatC(p, format = "f", digits = 3)))
q_fmt <- p_fmt

# ============================================================
# LOAD + FILTER TO PRIMARY IVW
# ============================================================
mr <- fread(in_path)

ivw <- mr[method == "Inverse variance weighted"]
setnames(ivw, c("b", "se", "pval"), c("estimate", "std.error", "p"), skip_absent = TRUE)

# per-study Z (TwoSampleMR does not provide it)
ivw[, statistic := estimate / std.error]

# attach family counts
if (!is.na(nfam_file) && file.exists(nfam_file)) {
  nfam <- fread(nfam_file)[, .(trait, ancestry, n_fam = as.numeric(n_fam))]
  ivw  <- merge(ivw, nfam, by = c("trait", "ancestry"), all.x = TRUE)
} else {
  ivw[, n_fam := n_fam_by_ancestry[ancestry]]
}

# valid rows only
ivw <- ivw[is.finite(estimate) & is.finite(std.error) & std.error > 0 &
           is.finite(statistic) & is.finite(n_fam) & n_fam > 0]

if (nrow(ivw) == 0) stop("No valid IVW rows (check n_fam config and input file).")

# ============================================================
# "ESTIMABLE IN ALL AVAILABLE ANCESTRIES" FILTER (matches PRS meta)
# ============================================================
n_anc_avail <- uniqueN(ivw$ancestry)
if (require_all_ancestries) {
  keep <- ivw[, .(k = uniqueN(ancestry)), by = trait][k == n_anc_avail, .(trait)]
  ivw  <- merge(ivw, keep, by = "trait")
  if (nrow(ivw) == 0)
    stop("No trait estimable in all ", n_anc_avail,
         " ancestries. Set require_all_ancestries <- FALSE for subset pooling.")
}

fwrite(ivw, file.path(mr_dir, "stouffer_meta_input_MR.tsv"), sep = "\t")

# ============================================================
# STOUFFER META (per trait), sqrt(n_fam) weights
# ============================================================
meta <- ivw[, {
  w_z <- sqrt(n_fam)   # Stouffer weight  (== PRS: sqrt(n_fam))
  w_b <- n_fam         # descriptive-beta weight (== PRS: n_fam)
  .(
    z_meta              = sum(w_z * statistic) / sqrt(sum(w_z^2)),
    beta_weighted       = sum(w_b * estimate) / sum(w_b),  # RISK-DIFFERENCE scale (LPM); NOT log-odds
    nsnp_total          = sum(nsnp, na.rm = TRUE),
    n_fam_total         = sum(n_fam),
    k_ancestries        = uniqueN(ancestry),
    ancestries_included = paste(sort(unique(ancestry)), collapse = "; ")
  )
}, by = trait]

meta[, p_value_meta := 2 * pnorm(abs(z_meta), lower.tail = FALSE)]
meta[, q_BH_meta    := p.adjust(p_value_meta, method = "BH")]   # across traits (meta collapsed the ancestry dim)
meta[, trait_full   := unname(trait_map[trait])]
meta[is.na(trait_full), trait_full := trait]

setorder(meta, trait_full)
fwrite(meta, file.path(mr_dir, "stouffer_meta_MR_ivw.tsv"), sep = "\t")

# ============================================================
# PAPER-READY (mirrors PRS meta table; effect is a descriptive
# weighted BETA on the risk-difference scale, no CI)
# ============================================================
paper <- as.data.frame(meta) %>%
  mutate(
    `Effect (beta)` = paste0(num2(beta_weighted, 3),
                             " (descriptive, n_fam-weighted; no CI\u2020)"),
    Display = paste0(
      "\u03b2 = ", num2(beta_weighted, 3), " (descriptive, n_fam-weighted); ",
      "Z = ", num2(z_meta), "; ",
      "p = ", p_fmt(p_value_meta), "; ",
      "BH q = ", q_fmt(q_BH_meta),
      ifelse(!is.na(q_BH_meta) & q_BH_meta < 0.05, " *", "")
    ),
    `Significant (BH q<0.05)` = !is.na(q_BH_meta) & q_BH_meta < 0.05,
    Term = "Within-family MR (IVW)"
  ) %>%
  select(
    Trait                    = trait_full,
    Term,
    `Meta Z`                 = z_meta,
    `Meta p-value`           = p_value_meta,
    `Meta BH q-value`        = q_BH_meta,   # rename to P_FDR here to match the per-ancestry MR table if preferred
    `Significant (BH q<0.05)`,
    `Beta, weighted`         = beta_weighted,
    `Effect (beta)`,
    `SNPs total`             = nsnp_total,
    `N families total`       = n_fam_total,
    `Number of ancestries`   = k_ancestries,
    `Ancestries included`    = ancestries_included,
    Display
  )

readr::write_csv(paper, file.path(mr_dir, "paper_ready_stouffer_meta_MR_ivw.csv"))

cat("Wrote:\n",
    " - stouffer_meta_input_MR.tsv\n",
    " - stouffer_meta_MR_ivw.tsv\n",
    " - paper_ready_stouffer_meta_MR_ivw.csv\n", sep = "")
print(paper)

# † Descriptive weighted effect only: Stouffer combines test statistics (Z),
#   not effect estimates, so this beta has no associated CI or standard error
#   and should not be interpreted as a pooled effect size. Reported on the
#   linear-probability (risk-difference) scale, hence beta rather than OR.
