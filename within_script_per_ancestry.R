# ============================================================
# Within-siblings PRS → ASD analysis — per ancestry + Stouffer meta
# Full-sibling families discordant for ASD; one PRS per trait
# Mirrors the structure of the perinatal within-sibling script.
# ============================================================
.libPaths(c("/hpc/users/asgelz01/R/libs", .libPaths()))

library(data.table)
library(dplyr)
library(tidyr)
library(purrr)
library(readr)
library(stringr)
library(lme4)
library(broom.mixed)

print(.libPaths())
sessionInfo()
packageVersion("Matrix")
packageVersion("lme4")

# ============================================================
# PATHS
# ============================================================

base_dir <- "/sc/arion/scratch/asgelz01"
prs_dir  <- "/sc/arion/work/asgelz01/PRS_scores"
out_dir  <- file.path(base_dir, "within")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

META_PATH <- file.path(base_dir, "SPARK.iWES_v3.2024_08.sample_metadata.tsv")

fam_files <- list(
  EUR = file.path(base_dir, "eur_ptdt_only.fam"),
  AFR = file.path(base_dir, "afr_ptdt_only.fam"),
  AMR = file.path(base_dir, "amr_ptdt_only.fam")
)

traits     <- c("MG", "BW", "GD", "GestDuration", "Rubella", "TBI")
ancestries <- c("EUR", "AFR", "AMR")

anc_map_full <- c(
  EUR = "European",
  AFR = "African",
  AMR = "Admixed American"
)

trait_map <- c(
  MG           = "Meningitis",
  BW           = "Birth weight",
  GD           = "Gestational diabetes",
  GestDuration = "Gestational duration",
  Rubella      = "Rubella",
  TBI          = "Traumatic brain injury"
)

min_family_size <- 2
min_cases       <- 5
min_controls    <- 5

# optional PCs if you later want them
pcs <- c()

# ============================================================
# HELPERS
# ============================================================

# Read a .sscore file and return raw PRS only — z-scaling happens later,
# inside each analytic subset (after family/discordance filtering).
read_sscore <- function(file) {
  dt <- fread(file)
  names(dt) <- sub("^#", "", names(dt))

  if (!"IID" %in% names(dt)) {
    stop(sprintf("IID column missing in %s", file))
  }

  if ("SCORE1_SUM" %in% names(dt)) {
    score_col <- "SCORE1_SUM"
  } else {
    score_candidates <- names(dt)[grepl("SCORE", names(dt), ignore.case = TRUE)]
    if (length(score_candidates) == 0) {
      stop(sprintf("No PRS score column found in %s", file))
    }
    score_col <- tail(score_candidates, 1)
  }

  dt[, .(IID, PRS_raw = get(score_col))]
}

zscore <- function(x) {
  s <- sd(x, na.rm = TRUE)
  m <- mean(x, na.rm = TRUE)
  if (is.na(s) || s == 0) return(rep(NA_real_, length(x)))
  (x - m) / s
}

safe_glmer <- function(formula, data) {
  tryCatch(
    suppressWarnings(
      glmer(
        formula = formula,
        data = data,
        family = binomial(),
        control = glmerControl(
          optimizer = "bobyqa",
          optCtrl = list(maxfun = 2e5)
        )
      )
    ),
    error = function(e) {
      message("Model failed: ", e$message)
      return(NULL)
    }
  )
}

# ----- Paper-ready formatting helpers -----
num2  <- function(x, digits = 2, na = "") {
  ifelse(is.na(x), na, formatC(x, format = "f", digits = digits))
}
p_fmt <- function(p, na = "") {
  ifelse(is.na(p), na,
         ifelse(p < 1e-4,
                formatC(p, format = "e", digits = 2),
                formatC(p, format = "f", digits = 3)))
}
q_fmt <- p_fmt

# Per-ancestry paper-ready table for a single term ("PRS_within" or "PRS_mean")
# Outcome is fixed (ASD), so rows are by trait.
build_per_ancestry_paper_table <- function(res_anc, term_keep, term_label) {
  res_anc %>%
    dplyr::filter(term == term_keep) %>%
    dplyr::mutate(sig_bh = !is.na(q_BH) & q_BH < 0.05) %>%
    dplyr::rowwise() %>%
    dplyr::mutate(
      `Effect (OR)` = ifelse(
        is.na(OR), "NA",
        paste0(num2(OR), " [", num2(CI_low), "\u2013", num2(CI_high), "]")
      ),
      Display = paste0(
        "\u03b2 ", ifelse(is.na(estimate), "NA", num2(estimate)), " (",
        ifelse(is.na(std.error), "NA", num2(std.error)), "); ",
        "OR ", ifelse(is.na(OR), "NA", num2(OR)),
        ifelse(is.na(OR), "", paste0(" [", num2(CI_low), "\u2013", num2(CI_high), "]")),
        "; p = ", ifelse(is.na(p), "NA", p_fmt(p)),
        "; BH q = ", ifelse(is.na(q_BH), "NA", q_fmt(q_BH)),
        ifelse(!is.na(q_BH) & q_BH < 0.05, " *", "")
      )
    ) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(Term = term_label) %>%
    dplyr::arrange(trait_full) %>%
    dplyr::select(
      `Trait`             = trait_full,
      `Term`,
      `Effect (OR)`,
      `Beta`              = estimate,
      `Standard error`    = std.error,
      `Odds ratio`        = OR,
      `CI lower`          = CI_low,
      `CI upper`          = CI_high,
      `p-value`           = p,
      `BH q-value`        = q_BH,
      `BH significant`    = sig_bh,
      `Individuals (n)`   = n_ind,
      `Families (n)`      = n_fam,
      `Cases`             = n_cases,
      `Controls`          = n_controls,
      Display
    )
}

# ============================================================
# LOAD METADATA
# ============================================================

meta <- fread(META_PATH, sep = "\t")

# expected metadata columns used below:
# spid, sfid, father, mother, sex, batch, identical_twins, asd

meta[, spid := as.character(spid)]
meta[, sfid := as.character(sfid)]
meta[, father := as.character(father)]
meta[, mother := as.character(mother)]

# affected status from metadata
meta[, affected := fifelse(
  asd %in% c(TRUE, "True", "TRUE", 1, "1"),
  1L, 0L
)]

# twin handling
meta[, identical_twins_raw := as.character(identical_twins)]

meta[, twin_partner := fifelse(
  grepl("^SP[0-9]+$", identical_twins_raw),
  identical_twins_raw,
  NA_character_
)]

meta[, is_twin_flag := identical_twins_raw %in% c(
  "TRUE", "True", "true", "1", "yes", "Yes", "Y", "y"
)]

meta[, twin_group := fifelse(
  !is.na(twin_partner),
  fifelse(
    spid < twin_partner,
    paste(spid, twin_partner, sep = "::"),
    paste(twin_partner, spid, sep = "::")
  ),
  fifelse(is_twin_flag, paste("FLAGGED", spid, sep = "::"), NA_character_)
)]

meta <- meta[, .(
  IID = spid,
  FID_meta = sfid,
  father,
  mother,
  sex,
  batch,
  affected,
  identical_twins_raw,
  twin_partner,
  is_twin_flag,
  twin_group
)]

meta[, sex := factor(sex)]
meta[, batch := factor(batch)]

# ============================================================
# BUILD MASTER FULL-SIBLING DATASET FROM FAM FILES
# ============================================================

fam_list <- list()

for (anc in ancestries) {
  fam <- fread(fam_files[[anc]], header = FALSE)
  setnames(fam, c("FID", "IID", "PAT", "MAT", "SEX_FAM", "PHENO"))

  fam[, IID := as.character(IID)]
  fam[, FID := as.character(FID)]
  fam[, PAT := as.character(PAT)]
  fam[, MAT := as.character(MAT)]
  fam[, ancestry := anc]

  # children only
  fam <- fam[PAT != "0" & MAT != "0"]

  fam_list[[anc]] <- fam[, .(FID, IID, PAT, MAT, ancestry)]
}

fam_all <- rbindlist(fam_list, fill = TRUE)
fam_all <- unique(fam_all, by = c("IID", "ancestry"))

# merge metadata onto fam-derived child set
sib_master <- merge(
  fam_all,
  meta,
  by = "IID",
  all.x = TRUE
)

# keep rows with affection status and model covariates
sib_master <- sib_master[
  !is.na(affected) &
  !is.na(sex) &
  !is.na(batch) &
  batch != ""
]

# family identifier — already ancestry-specific by construction
sib_master[, family_pair := paste(ancestry, PAT, MAT, sep = "::")]

# keep one representative per identical-twin group where pairing is known
n_before_twins <- nrow(sib_master)
setorder(sib_master, family_pair, IID)

non_twins <- sib_master[is.na(twin_group) | grepl("^FLAGGED::", twin_group)]
twins_known_pair <- sib_master[!is.na(twin_group) & !grepl("^FLAGGED::", twin_group)]
twins_known_pair <- twins_known_pair[, .SD[1], by = twin_group]

sib_master <- rbindlist(list(non_twins, twins_known_pair), fill = TRUE)
setorder(sib_master, family_pair, IID)

cat("Removed extra identical-twin rows:", n_before_twins - nrow(sib_master), "\n")
cat("Known twin-pair groups retained with one representative:",
    uniqueN(twins_known_pair$twin_group), "\n")

sib_master[, sex := factor(sex)]
sib_master[, batch := factor(batch)]

# write the master file (BEFORE per-ancestry filters that may vary by trait)
fwrite(
  sib_master,
  file = file.path(out_dir, "sibling_case_control_master.tsv"),
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

# ============================================================
# MAIN LOOP: PER ANCESTRY, then PER TRAIT
# ============================================================

all_anc_res <- list()

for (code in ancestries) {

  anc_label  <- anc_map_full[[code]]
  cat("\n=================================================\n")
  cat("Ancestry:", anc_label, "(", code, ")\n")
  cat("=================================================\n")

  # restrict master to this ancestry
  sib_anc <- sib_master[ancestry == code]

  if (nrow(sib_anc) == 0) {
    cat("  No individuals for ancestry — skipping.\n")
    next
  }

  # ancestry-level family-size + ASD discordance filter
  pair_sizes <- sib_anc[, .N, by = family_pair]
  sib_anc <- sib_anc[family_pair %in% pair_sizes[N >= min_family_size, family_pair]]

  pair_var <- sib_anc[, .(n_aff = uniqueN(affected)), by = family_pair]
  sib_anc <- sib_anc[family_pair %in% pair_var[n_aff > 1, family_pair]]

  cat("  Discordant full-sibling families:", uniqueN(sib_anc$family_pair), "\n")
  cat("  Individuals:", nrow(sib_anc),
      " | Cases:", sum(sib_anc$affected == 1),
      " | Controls:", sum(sib_anc$affected == 0), "\n")

  if (nrow(sib_anc) == 0) {
    cat("  Nothing left after family/discordance filter — skipping.\n")
    next
  }

  res_anc_list <- list()

  for (trait in traits) {

    cat("\n  ----- Trait:", trait, "-----\n")

    sscore_file <- file.path(prs_dir, paste0("PRS_", trait, "_", code, ".sscore"))
    if (!file.exists(sscore_file)) {
      cat("    Missing PRS file:", sscore_file, " — skipping trait.\n")
      next
    }

    prs_dt <- tryCatch(
      read_sscore(sscore_file),
      error = function(e) { message("    Could not read: ", e$message); NULL }
    )
    if (is.null(prs_dt)) next

    prs_dt[, IID := as.character(IID)]

    # merge to ancestry subset
    dat <- merge(sib_anc, prs_dt, by = "IID", all = FALSE)

    # re-apply family-size + discordance after PRS merge
    pair_sizes2 <- dat[, .N, by = family_pair]
    dat <- dat[family_pair %in% pair_sizes2[N >= min_family_size, family_pair]]

    pair_var2 <- dat[, .(n_aff = uniqueN(affected)), by = family_pair]
    dat <- dat[family_pair %in% pair_var2[n_aff > 1, family_pair]]

    n_cases_t    <- sum(dat$affected == 1, na.rm = TRUE)
    n_controls_t <- sum(dat$affected == 0, na.rm = TRUE)

    cat("    After PRS merge — cases:", n_cases_t,
        "| controls:", n_controls_t,
        "| families:", uniqueN(dat$family_pair), "\n")

    if (n_cases_t < min_cases || n_controls_t < min_controls) {
      cat("    Skipping: too few cases/controls.\n")
      next
    }

    # z-scale PRS *within* this ancestry's analytic subset, then decompose
    dat[, PRS_z      := zscore(PRS_raw)]
    dat[, PRS_mean   := mean(PRS_z, na.rm = TRUE), by = family_pair]
    dat[, PRS_within := PRS_z - PRS_mean]

    fwrite(
      dat,
      file = file.path(out_dir,
                       paste0("analysis_dataset_", trait, "_", code, ".tsv")),
      sep = "\t", quote = FALSE, na = "NA"
    )

    keep_cols <- c("IID", "FID", "family_pair", "ancestry",
                   "sex", "batch", "affected",
                   "PRS_z", "PRS_mean", "PRS_within", pcs)
    keep_cols <- intersect(keep_cols, names(dat))
    dsub <- dat[, ..keep_cols]

    needed <- c("affected", "PRS_mean", "PRS_within", "sex", "batch", pcs)
    dsub <- dsub[complete.cases(dsub[, ..needed])]

    form_txt <- paste(
      "affected ~ PRS_mean + PRS_within + sex + batch",
      if (length(pcs) > 0) paste("+", paste(pcs, collapse = " + ")) else "",
      "+ (1 | family_pair)"
    )
    cat("    Formula:", form_txt, "\n")

    fit <- safe_glmer(as.formula(form_txt), dsub)
    if (is.null(fit)) {
      cat("    Model failed for", trait, "in", anc_label, "\n")
      next
    }

    # tidy & enrich
    tidy_fit <- as.data.table(broom.mixed::tidy(fit, effects = "fixed"))
    tidy_fit <- tidy_fit[term %in% c("PRS_within", "PRS_mean")]

    # separation guard: drop implausible estimates
    if (any(abs(tidy_fit$estimate) > 10, na.rm = TRUE)) {
      cat("    Separation guard tripped (|beta| > 10) for", trait, "in", anc_label,
          " — recording as NA.\n")
      tidy_fit[, `:=`(
        estimate = NA_real_, std.error = NA_real_,
        statistic = NA_real_, p.value = NA_real_
      )]
    }

    n_eff_t <- if (n_cases_t > 0 && n_controls_t > 0) {
      4 / ((1 / n_cases_t) + (1 / n_controls_t))
    } else NA_real_

    tidy_fit[, `:=`(
      trait      = trait,
      ancestry   = anc_label,
      n_ind      = nrow(dsub),
      n_fam      = uniqueN(dsub$family_pair),
      n_cases    = n_cases_t,
      n_controls = n_controls_t,
      n_eff      = n_eff_t,
      OR         = exp(estimate),
      CI_low     = exp(estimate - 1.96 * std.error),
      CI_high    = exp(estimate + 1.96 * std.error)
    )]

    setnames(tidy_fit, c("p.value"), c("p"))

    res_anc_list[[trait]] <- tidy_fit
  }  # end trait loop

  if (length(res_anc_list) == 0) {
    cat("\n  No successful trait models for", anc_label, "\n")
    next
  }

  res_anc <- rbindlist(res_anc_list, fill = TRUE)

  # label traits
  res_anc[, trait_full := unname(trait_map[trait])]
  res_anc[is.na(trait_full), trait_full := trait]

  # BH q within term, across traits
  res_anc[, q_BH := NA_real_]
  for (tm in c("PRS_within", "PRS_mean")) {
    idx <- which(res_anc$term == tm & !is.na(res_anc$p))
    if (length(idx) > 0) {
      res_anc[idx, q_BH := p.adjust(p, method = "BH")]
    }
  }

  # write per-ancestry results
  out_path <- file.path(out_dir,
                        paste0("within_siblings_", gsub(" ", "_", anc_label), ".tsv"))
  fwrite(res_anc, out_path, sep = "\t")
  cat("\n  Wrote per-ancestry results:", out_path, "\n")

  # paper-ready per-ancestry tables (one per term)
  term_labels <- c(
    PRS_within = "Within-family (PRS_within)",
    PRS_mean   = "Between-family (PRS_mean)"
  )
  for (term_keep in c("PRS_within", "PRS_mean")) {
    paper_anc <- build_per_ancestry_paper_table(
      as.data.frame(res_anc), term_keep, term_labels[[term_keep]]
    )
    paper_tag <- if (term_keep == "PRS_within") "within" else "between"
    paper_path <- file.path(
      out_dir,
      paste0("paper_ready_", paper_tag, "_sibs_",
             gsub(" ", "_", anc_label), ".csv")
    )
    readr::write_csv(paper_anc, paper_path)
    cat("  Wrote paper-ready:", paper_path, "\n")
  }

  all_anc_res[[anc_label]] <- res_anc
}

# ============================================================
# STOUFFER META — across ancestries
# Separately for PRS_within (sqrt(n_fam) weights) and PRS_mean (sqrt(n_eff))
# ============================================================

if (length(all_anc_res) >= 2) {

  res_meta_input <- rbindlist(all_anc_res, fill = TRUE)

  # valid rows only
  res_meta_input <- res_meta_input[
    term %in% c("PRS_within", "PRS_mean") &
    !is.na(estimate) &
    !is.na(std.error) &
    std.error > 0 &
    !is.na(statistic) &
    !is.na(n_eff) & n_eff > 0
  ]

  # only keep trait × term combinations available in ALL available ancestries
  n_anc_avail <- length(all_anc_res)
  keep_trait_term <- res_meta_input[, .(k = uniqueN(ancestry)), by = .(trait, term)]
  keep_trait_term <- keep_trait_term[k == n_anc_avail, .(trait, term)]

  res_meta_input <- merge(res_meta_input, keep_trait_term,
                          by = c("trait", "term"))

  if (nrow(res_meta_input) == 0) {
    message("\nNo trait × term combinations available in all ",
            n_anc_avail, " ancestries — skipping meta-analysis.")
  } else {

    fwrite(res_meta_input,
           file.path(out_dir, "stouffer_meta_input.tsv"),
           sep = "\t")

    run_stouffer <- function(df_term, term_label) {
      df <- as.data.table(df_term)
      df[, weight_stouffer := if (term_label == "PRS_within") sqrt(n_fam)
                              else sqrt(n_eff)]
      df[, weight_beta     := if (term_label == "PRS_within") n_fam
                              else n_eff]
      df <- df[!is.na(weight_stouffer) & weight_stouffer > 0 &
               !is.na(weight_beta)     & weight_beta     > 0]

      df[, .(
        term                = term_label,
        z_meta              = sum(weight_stouffer * statistic, na.rm = TRUE) /
                              sqrt(sum(weight_stouffer^2, na.rm = TRUE)),
        n_ind_total         = sum(n_ind, na.rm = TRUE),
        n_fam_total         = sum(n_fam, na.rm = TRUE),
        n_cases_total       = sum(n_cases, na.rm = TRUE),
        n_controls_total    = sum(n_controls, na.rm = TRUE),
        n_eff_total         = sum(n_eff, na.rm = TRUE),
        k_ancestries        = uniqueN(ancestry),
        ancestries_included = paste(sort(unique(ancestry)), collapse = "; "),
        beta_weighted       = sum(weight_beta * estimate, na.rm = TRUE) /
                              sum(weight_beta, na.rm = TRUE)
      ), by = .(trait, trait_full)][
        , `:=`(
          p_value_meta = 2 * pnorm(abs(z_meta), lower.tail = FALSE),
          OR_weighted  = exp(beta_weighted)
        )
      ][
        , q_BH_meta := p.adjust(p_value_meta, method = "BH")
      ][]
    }

    meta_within  <- run_stouffer(
      res_meta_input[term == "PRS_within"], "PRS_within"
    )
    meta_between <- run_stouffer(
      res_meta_input[term == "PRS_mean"],   "PRS_mean"
    )

    fwrite(meta_within,
           file.path(out_dir, "stouffer_meta_within_family.tsv"),
           sep = "\t")
    fwrite(meta_between,
           file.path(out_dir, "stouffer_meta_between_family.tsv"),
           sep = "\t")
    cat("\nWrote Stouffer meta results.\n")
    print(meta_within)
    print(meta_between)

    # ---- Paper-ready Stouffer meta tables ----
    build_meta_paper_table <- function(meta_df, term_label) {
      weight_descr <- if (term_label == "PRS_within") "n_fam-weighted" else "n_eff-weighted"
      as.data.frame(meta_df) %>%
        dplyr::mutate(
          `Effect (OR)` = paste0(
            num2(OR_weighted),
            " (descriptive, ", weight_descr, "; no CI\u2020)"
          ),
          Display = paste0(
            "\u03b2 = ", num2(beta_weighted), "; ",
            "OR ", num2(OR_weighted), " (descriptive, ", weight_descr, "); ",
            "Z = ", num2(z_meta), "; ",
            "p = ", p_fmt(p_value_meta), "; ",
            "BH q = ", q_fmt(q_BH_meta),
            ifelse(!is.na(q_BH_meta) & q_BH_meta < 0.05, " *", "")
          ),
          `Significant (BH q<0.05)` = !is.na(q_BH_meta) & q_BH_meta < 0.05,
          Term = term_label
        ) %>%
        dplyr::select(
          `Trait`                       = trait_full,
          `Term`,
          `Meta Z`                      = z_meta,
          `Meta p-value`                = p_value_meta,
          `Meta BH q-value`             = q_BH_meta,
          `Significant (BH q<0.05)`,
          `Beta, weighted`              = beta_weighted,
          `OR, weighted`                = OR_weighted,
          `Effect (OR)`,
          `N individuals total`         = n_ind_total,
          `N families total`            = n_fam_total,
          `Cases total`                 = n_cases_total,
          `Controls total`              = n_controls_total,
          `Effective sample size total` = n_eff_total,
          `Number of ancestries`        = k_ancestries,
          `Ancestries included`         = ancestries_included,
          Display
        )
    }

    meta_within_paper  <- build_meta_paper_table(meta_within,  "PRS_within")
    meta_between_paper <- build_meta_paper_table(meta_between, "PRS_mean")

    readr::write_csv(meta_within_paper,
                     file.path(out_dir, "paper_ready_stouffer_meta_within_family.csv"))
    readr::write_csv(meta_between_paper,
                     file.path(out_dir, "paper_ready_stouffer_meta_between_family.csv"))

    cat("Wrote paper-ready Stouffer meta tables.\n")
    print(meta_within_paper)
    print(meta_between_paper)
  }

} else {
  message("\nFewer than 2 ancestries with results — skipping meta-analysis.")
}

cat("\n=== Done ===\n")
cat("Output directory:", out_dir, "\n")
