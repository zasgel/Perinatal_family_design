# ============================================================
# Cross-ancestry Stouffer meta-analysis of within-family MR (IVW)
# ============================================================

library(data.table)
library(dplyr)
library(readr)

base_dir    <- "/sc/arion/scratch/asgelz01"
mr_dir      <- file.path(base_dir, "mr_results")
outcome_dir <- file.path(base_dir, "mr_within_family_snp_effects")
in_path     <- file.path(mr_dir, "mr_results_all_traits_combined.tsv")

# ------------------------------------------------------------
# CONFIG 1 — informative-sibship counts for the sqrt(N) Stouffer weight
# ------------------------------------------------------------
strict_harmonised_weights <- TRUE

read_nfam <- function(trait, ancestries_needed) {
  f <- file.path(outcome_dir, paste0(trait, "_within_family_snp_outcome.tsv"))
  if (!file.exists(f)) return(NULL)
  d <- fread(f)
  if (!all(c("ancestry", "SNP", nfam_column) %in% names(d))) return(NULL)
  d <- d[ancestry %in% ancestries_needed]
  if (nrow(d) == 0) return(NULL)

  rbindlist(lapply(unique(d$ancestry), function(anc) {
    hfile <- file.path(mr_dir, paste0(trait, "_", anc, "_harmonised.tsv"))
    sub   <- d[ancestry == anc]
    used_harmonised <- FALSE

    if (file.exists(hfile)) {
      h <- fread(hfile)
      if ("SNP" %in% names(h)) {
        keep <- unique(as.character(h$SNP))
        if (length(keep)) {
          sub <- sub[SNP %in% keep]
          used_harmonised <- TRUE
        }
      }
    }
    if (!used_harmonised) {
      msg <- sprintf("No harmonised SNP list for %s %s (expected %s).", trait, anc, hfile)
      if (strict_harmonised_weights)
        stop(msg, " Weights must be computed over the SNPs that actually entered ",
             "each IVW estimate; rerun the forward MR so the harmonised files ",
             "exist, or set strict_harmonised_weights <- FALSE for an ",
             "exploratory run.", call. = FALSE)
      warning(msg, " Weight computed over ALL outcome SNPs.", call. = FALSE)
    }
    if (nrow(sub) == 0) return(NULL)

    data.table(
      trait                   = trait,
      ancestry                = anc,
      # median number of sibships in which siblings actually DIFFER at the SNP,
      # across the SNPs that entered this cell's IVW estimate
      n_fam_informative       = as.numeric(median(sub[[nfam_column]], na.rm = TRUE)),
      n_fam_informative_min   = as.numeric(min(sub[[nfam_column]],    na.rm = TRUE)),
      n_fam_informative_max   = as.numeric(max(sub[[nfam_column]],    na.rm = TRUE)),
      n_snps_weighted         = nrow(sub),
      weight_column           = nfam_column,
      weight_source           = if (used_harmonised) "harmonised" else "all outcome SNPs")
  }), fill = TRUE)
}

# ------------------------------------------------------------
# CONFIG 2 — pooling rule
# ------------------------------------------------------------
require_all_ancestries <- TRUE
required_ancestries <- c("EUR", "AFR", "AMR")

trait_map <- c(
  BW = "Birth weight", GD = "Gestational diabetes", MG = "Meningitis",
  GestD = "Gestational duration", Rubella = "Rubella",
  TBI = "Traumatic brain injury"
)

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

# attach family counts from the outcome files, for the trait x ancestry cells
# that actually have an IVW estimate
needed <- unique(ivw[, .(trait, ancestry)])
nfam <- rbindlist(
  lapply(unique(needed$trait), function(tr)
    read_nfam(tr, needed[trait == tr, ancestry])),
  fill = TRUE)
if (is.null(nfam) || nrow(nfam) == 0)
  stop("Could not read informative-sibship counts from any outcome file in ", outcome_dir)
ivw <- merge(ivw, nfam, by = c("trait", "ancestry"), all.x = TRUE)

cat("\nFamily counts used for Stouffer weights (median ", nfam_column,
    " across each cell's HARMONISED SNPs):\n", sep = "")
print(nfam[order(trait, ancestry)])

missing_nfam <- ivw[!is.finite(n_fam_informative), .(trait, ancestry)]
if (nrow(missing_nfam)) {
  cat("\nWARNING: no family count for these cells; they are dropped:\n")
  print(missing_nfam)
}

# valid rows only
ivw <- ivw[is.finite(estimate) & is.finite(std.error) & std.error > 0 &
           is.finite(statistic) & is.finite(n_fam_informative) & n_fam_informative > 0]

if (nrow(ivw) == 0) stop("No valid IVW rows (check the weight config and input file).")

# ============================================================
# "ESTIMABLE IN ALL AVAILABLE ANCESTRIES" FILTER
# ============================================================
n_anc_avail <- uniqueN(ivw$ancestry)
missing_anc <- setdiff(required_ancestries, unique(ivw$ancestry))
if (length(missing_anc))
  cat("\nNOTE: required ancestry/ancestries absent from ALL traits: ",
      paste(missing_anc, collapse = ", "), "\n", sep = "")

if (require_all_ancestries) {
  kcount <- ivw[ancestry %in% required_ancestries,
                .(k = uniqueN(ancestry),
                  have = paste(sort(unique(ancestry)), collapse = ";")), by = trait]
  dropped <- kcount[k < length(required_ancestries)]
  if (nrow(dropped)) {
    cat("\nTraits NOT estimable in all required ancestries (",
        paste(required_ancestries, collapse = ", "),
        ") and therefore excluded (set require_all_ancestries <- FALSE to pool",
        " over available ancestries instead):\n", sep = "")
    print(dropped)
  }
  keep <- kcount[k == length(required_ancestries), .(trait)]
  ivw  <- merge(ivw, keep, by = "trait")
  if (nrow(ivw) == 0)
    stop("No trait estimable in all required ancestries (",
         paste(required_ancestries, collapse = ", "),
         "). Set require_all_ancestries <- FALSE for subset pooling.")
}

fwrite(ivw, file.path(mr_dir, "stouffer_meta_input_MR.tsv"), sep = "\t")

# ============================================================
# STOUFFER META (per trait), sqrt(n_fam_informative) weights
# ============================================================
meta <- ivw[, {
  w_z <- sqrt(n_fam_informative)   # Stouffer weight
  w_b <- n_fam_informative         # descriptive-beta weight
  .(
    z_meta              = sum(w_z * statistic) / sqrt(sum(w_z^2)),
    beta_weighted       = sum(w_b * estimate) / sum(w_b),  # RISK-DIFFERENCE scale (LPM); NOT log-odds
    nsnp_total          = sum(nsnp, na.rm = TRUE),
    # Sum of the ANCESTRY-LEVEL MEDIAN informative-sibship counts. Ancestry
    # groups are disjoint so summing is meaningful, but this is NOT a unique
    # count of families in the analysis and must not be reported as one.
    n_fam_informative_sum   = sum(n_fam_informative),
    n_fam_informative_range = paste0(min(n_fam_informative_min), "-",
                                     max(n_fam_informative_max)),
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
# PAPER-READY
# ============================================================
paper <- as.data.frame(meta) %>%
  mutate(
    `Effect (beta)` = paste0(num2(beta_weighted, 3),
                             " (descriptive, informative-sibship-weighted; no CI\u2020)"),
    Display = paste0(
      "\u03b2 = ", num2(beta_weighted, 3),
      " (descriptive, informative-sibship-weighted); ",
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
    `Informative sibships, summed across ancestries` = n_fam_informative_sum,
    `Informative sibships, range across SNPs`        = n_fam_informative_range,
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

