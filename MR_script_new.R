.libPaths(c("/hpc/users/asgelz01/R/library", .libPaths()))
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(TwoSampleMR)
})

# =========================================================
# PATHS & SETUP
# =========================================================
base_dir    <- "/sc/arion/scratch/asgelz01"
clump_dir   <- file.path(base_dir, "clumped")
sumstat_dir <- file.path(base_dir, "sumstats")
outcome_dir <- file.path(base_dir, "mr_within_family_snp_effects")
mr_dir      <- file.path(base_dir, "mr_results")
dir.create(mr_dir, showWarnings = FALSE, recursive = TRUE)

# PB added back (gestational-duration / GAraw instrument)
traits <- c("BW", "GD", "MG", "PB", "Rubella", "TBI")

sumstat_files <- list(
  BW      = "Birth_weight_prscs_sumstats_se.txt",
  GD      = "Gestational_diabetes_prscs_sumstats_se.txt",
  MG      = "Meningitis_prscs_sumstats_se.txt",
  PB      = "Premature_birth_prscs_sumstats_se.txt",   # built from GAraw (native SE col 9, EAF col 6)
  Rubella = "Rubella_prscs_sumstats_se.txt",
  TBI     = "TBI_prscs_sumstats_se.txt"
)

clump_files <- list(
  BW      = "BW_clumped.clumped",
  GD      = "GD_clumped.clumped",
  MG      = "MG_clumped.clumped",
  PB      = "PB_clumped.clumped",
  Rubella = "Rubella_clumped.clumped",
  TBI     = "TBI_clumped.clumped"
)

# Target allele map (for outcome other-allele recovery).
# The unordered {A1,A2} pair is the same across ancestries; union covers any
# SNP present in any of the three bims.
bim_files <- c(
  file.path(base_dir, "eur_final_rsid.bim"),
  file.path(base_dir, "afr_final_rsid.bim"),
  file.path(base_dir, "amr_final_rsid.bim")
)
allele_map <- unique(
  rbindlist(lapply(bim_files, function(f) {
    fread(f, header = FALSE,
          col.names = c("CHR", "SNP", "CM", "BP", "A1", "A2"))[, .(SNP, A1, A2)]
  })),
  by = "SNP"
)

# =========================================================
# HELPERS
# =========================================================

read_clumped_snps <- function(clump_file) {
  x <- fread(clump_file, fill = TRUE)
  if (!("SNP" %in% names(x))) stop("No SNP column in: ", clump_file)
  unique(na.omit(x$SNP))
}

prepare_exposure <- function(sumstat_file, snps, trait_name) {
  exp <- fread(sumstat_file)

  exp <- exp[SNP %in% snps, .(
    SNP,
    effect_allele.exposure = as.character(A1),
    other_allele.exposure  = as.character(A2),
    eaf.exposure  = as.numeric(EAF),
    beta.exposure = as.numeric(BETA),
    se.exposure   = suppressWarnings(as.numeric(SE)),
    pval.exposure = as.numeric(P)
  )]

  # --- SE FIX -------------------------------------------------------------
  # Impute SE from beta and p where SE is missing. Floor p at 1e-300 so that
  # p-values that underflow to 0 (your strongest instruments) still get a
  # finite z instead of qnorm(0) = Inf -> se = 0 -> silently dropped.
  exp[is.na(se.exposure),
      se.exposure := abs(beta.exposure) /
                     qnorm(pmax(pval.exposure, 1e-300) / 2, lower.tail = FALSE)]
  # -----------------------------------------------------------------------

  exp <- exp[!is.na(beta.exposure) & !is.na(se.exposure) & se.exposure > 0]
  exp[, exposure := trait_name]
  exp <- unique(exp, by = "SNP")

  return(exp)
}

prepare_outcome <- function(outcome_file) {
  out <- fread(outcome_file)
  out[, SNP := trimws(as.character(SNP))]

  # --- HARMONISATION FIX --------------------------------------------------
  # Recover the outcome other allele from the target bim so harmonise_data
  # can align both alleles (and identify/drop palindromes) under action = 2.
  out <- merge(out, allele_map, by = "SNP", all.x = TRUE)

  out[, `:=`(
    effect_allele.outcome = as.character(effect_allele_spark),
    other_allele.outcome  = fifelse(effect_allele_spark == A1, A2,
                             fifelse(effect_allele_spark == A2, A1, NA_character_)),
    eaf.outcome  = NA_real_,            # dummy: clears the eaf.outcome lookup error
    beta.outcome = as.numeric(beta.outcome),
    se.outcome   = as.numeric(se.outcome),
    pval.outcome = as.numeric(pval.outcome),
    ancestry     = as.character(ancestry),
    outcome      = "ASD"
  )]
  # -----------------------------------------------------------------------

  # Keep only rows where both alleles resolved (effect allele matched the bim pair)
  out <- out[!is.na(effect_allele.outcome) & !is.na(other_allele.outcome)]
  unique(out, by = c("SNP", "ancestry"))
}

run_one_mr <- function(exp_dat, out_dat, trait_name, anc, mr_dir) {

  exp_dat <- as.data.table(exp_dat)
  out_dat <- as.data.table(out_dat)

  exp_dat[, id.exposure := trait_name]
  out_dat[, id.outcome  := paste0("ASD_", anc)]

  # action = 2: align non-palindromic SNPs using both alleles; with no outcome
  # EAF available, strand-ambiguous palindromes are dropped rather than guessed.
  harmonised <- harmonise_data(
    exposure_dat = as.data.frame(exp_dat),
    outcome_dat  = as.data.frame(out_dat),
    action       = 2
  )

  harmonised <- subset(harmonised, mr_keep == TRUE)

  # IVW and sensitivity tests require at least 2 SNPs
  if (nrow(harmonised) < 2) {
    message("    Skipping ", trait_name, " ", anc, ": < 2 SNPs after harmonisation")
    return(NULL)
  }

  harmonised <- as.data.table(harmonised)
  harmonised[, F_stat := (beta.exposure / se.exposure)^2]
  message("    Final SNPs: ", nrow(harmonised),
          " | Mean F: ", round(mean(harmonised$F_stat), 2))

  # Execute analysis suite
  res     <- tryCatch(mr(harmonised,
                         method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median")),
                      error = function(e) NULL)
  singles <- tryCatch(mr_singlesnp(harmonised),        error = function(e) NULL)
  het     <- tryCatch(mr_heterogeneity(harmonised),    error = function(e) NULL)
  pleio   <- tryCatch(mr_pleiotropy_test(harmonised),  error = function(e) NULL)

  # Write individual-level files
  prefix <- paste0(trait_name, "_", anc)
  if (!is.null(res))     fwrite(res,     file.path(mr_dir, paste0(prefix, "_mr_results.tsv")),   sep = "\t")
  if (!is.null(singles)) fwrite(singles, file.path(mr_dir, paste0(prefix, "_single_snp.tsv")),   sep = "\t")
  if (!is.null(het))     fwrite(het,     file.path(mr_dir, paste0(prefix, "_heterogeneity.tsv")), sep = "\t")
  if (!is.null(pleio))   fwrite(pleio,   file.path(mr_dir, paste0(prefix, "_pleiotropy.tsv")),   sep = "\t")

  return(res)
}

# =========================================================
# MAIN LOOP
# =========================================================
all_results <- list()

for (trait in traits) {
  message("Processing: ", trait)

  snps <- read_clumped_snps(file.path(clump_dir, clump_files[[trait]]))
  exp  <- prepare_exposure(file.path(sumstat_dir, sumstat_files[[trait]]), snps, trait)
  out  <- prepare_outcome(file.path(outcome_dir, paste0(trait, "_within_family_snp_outcome.tsv")))

  for (anc in unique(out$ancestry)) {
    message("  Ancestry: ", anc)
    out_anc <- out[ancestry == anc]

    res <- run_one_mr(exp, out_anc, trait, anc, mr_dir)

    if (!is.null(res)) {
      res <- as.data.table(res)
      res[, `:=`(trait = trait, ancestry = anc)]
      all_results[[paste(trait, anc, sep = "_")]] <- res
    }
  }
}

# =========================================================
# AGGREGATION & FDR CORRECTION
# =========================================================
if (length(all_results) > 0) {
  combined <- rbindlist(all_results, fill = TRUE)

  # --- FDR FIX ------------------------------------------------------------
  # Correct across PRIMARY IVW tests only (one per trait x ancestry).
  # Egger / weighted median are sensitivity analyses of the same hypothesis,
  # so they are reported but left out of the multiple-testing count.
  combined[, p_fdr := NA_real_]
  combined[method == "Inverse variance weighted",
           p_fdr := p.adjust(pval, method = "BH")]
  # -----------------------------------------------------------------------

  fwrite(combined, file.path(mr_dir, "mr_results_all_traits_combined.tsv"), sep = "\t")
  message("Master results table saved (FDR across IVW primary tests).")
}

message("Done. Results at: ", mr_dir)
