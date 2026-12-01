# =====================================================================
# Reverse-direction TWO-SAMPLE MR: ASD (exposure) -> perinatal traits (outcome)
# =====================================================================
suppressPackageStartupMessages({
  library(data.table); library(TwoSampleMR); library(ieugwasr); library(tibble)
})
has_presso <- requireNamespace("MRPRESSO", quietly = TRUE)
if (has_presso) suppressPackageStartupMessages(library(MRPRESSO))
setDTthreads(4); options(timeout = 600)

## ------------------------------ CONFIG ------------------------------
asd_file    <- "/sc/arion/scratch/asgelz01/sumstats/iPSYCH-PGC_ASD_Nov2017.gz"  
sumstat_dir <- "/sc/arion/work/asgelz01/sumstats"       
ref_bfile   <- "/sc/arion/scratch/asgelz01/EUR"            
plink_bin   <- unname(Sys.which("plink"))                     
out_root    <- "/sc/arion/scratch/asgelz01/mr_results_reverse"

pthr        <- 5e-6            
clump_r2    <- 0.001
clump_kb    <- 10000
MIN_SNPS    <- 3             
make_plots  <- TRUE

# --- MR-PRESSO settings ---
PRESSO_MIN_SNPS  <- 4      
PRESSO_NBDIST    <- 10000 
PRESSO_SIGTHRESH <- 0.05  
PRESSO_SEED      <- 20260910 

traits <- list(
  BW      = list(file="Birth_weight_prscs_sumstats_se.txt",         snp="SNP", ea="A1", oa="A2", beta="BETA", se="SE", p="P", eaf="EAF", label="Birth weight"),
  GD      = list(file="Gestational_diabetes_prscs_sumstats_se.txt", snp="SNP", ea="A1", oa="A2", beta="BETA", se="SE", p="P", eaf="EAF", label="Gestational diabetes"),
  MG      = list(file="Meningitis_prscs_sumstats_se.txt",           snp="SNP", ea="A1", oa="A2", beta="BETA", se="SE", p="P", eaf="EAF", label="Meningitis"),
  GestD   = list(file="GestDuration_prscs_sumstats_se.txt",         snp="SNP", ea="A1", oa="A2", beta="BETA", se="SE", p="P", eaf="EAF", label="Gestational duration"),
  Rubella = list(file="Rubella_prscs_sumstats_se.txt",              snp="SNP", ea="A1", oa="A2", beta="BETA", se="SE", p="P", eaf="EAF", label="Rubella"),
  TBI     = list(file="TBI_prscs_sumstats_se.txt",                  snp="SNP", ea="A1", oa="A2", beta="BETA", se="SE", p="P", eaf="EAF", label="Traumatic brain injury")
)
## --------------------------------------------------------------------

if (plink_bin == "") stop("plink not found on PATH - `module load plink/1.90` or set plink_bin.")
if (!has_presso) message("NOTE: MRPRESSO package not installed - MR-PRESSO will be skipped. ",
                         "Install with: install.packages('remotes'); ",
                         "remotes::install_github('rondolab/MR-PRESSO')")

ts <- format(Sys.time(), "%Y%m%d_%H%M%S")
outdir <- file.path(out_root, paste0("ASD_to_traits_", ts))
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
logf <- file.path(outdir, "log.txt")
logmsg <- function(...) cat(sprintf("[%s] %s\n", Sys.time(), sprintf(...)), file = logf, append = TRUE)
logmsg("Start. Output: %s", outdir)

# ---- ASD exposure: beta = log(OR); pre-filter to p < threshold ----
asd <- fread(asd_file)
setnames(asd, tolower(names(asd)))
asd <- asd[order(p)][!duplicated(snp)]                 # de-dup rsIDs, keep lowest P
asd[, beta := log(or)]
asd_sig <- asd[p < pthr,
               .(SNP = snp, effect_allele = toupper(a1), other_allele = toupper(a2),
                 beta = beta, se = se, pval = p)]
asd_tmp <- file.path(outdir, "asd_exposure_suggestive.tsv")
fwrite(asd_sig, asd_tmp, sep = "\t")
logmsg("ASD SNPs with p < %.0e: %d", pthr, nrow(asd_sig))

exposure_all <- read_exposure_data(
  filename = asd_tmp, sep = "\t",
  snp_col = "SNP", beta_col = "beta", se_col = "se",
  effect_allele_col = "effect_allele", other_allele_col = "other_allele",
  pval_col = "pval")                                   # no eaf_col: Grove has no frequencies
exposure_all$exposure <- "ASD"

clumped <- tryCatch(
  ld_clump_local(
    tibble(rsid = exposure_all$SNP, pval = exposure_all$pval.exposure),
    bfile = ref_bfile, plink_bin = plink_bin,
    clump_r2 = clump_r2, clump_kb = clump_kb, clump_p = pthr),
  error = function(e) { logmsg("clump error: %s", conditionMessage(e)); NULL })
if (is.null(clumped) || nrow(clumped) == 0) stop("No ASD instruments after clumping.")

exp_dat <- exposure_all[exposure_all$SNP %in% clumped$rsid, , drop = FALSE]
logmsg("Independent ASD instruments (p < %.0e): %d", pthr, nrow(exp_dat))

read_trait_outcome <- function(cfg, snps) {
  d <- fread(file.path(sumstat_dir, cfg$file))
  d <- d[get(cfg$snp) %in% snps]
  if (nrow(d) == 0) return(NULL)
  d <- d[order(get(cfg$p))][!duplicated(get(cfg$snp))] # de-dup rsIDs, keep lowest P
  tmp <- tempfile(fileext = ".tsv"); fwrite(d, tmp, sep = "\t")
  out <- read_outcome_data(
    snps = snps, filename = tmp, sep = "\t",
    snp_col = cfg$snp, beta_col = cfg$beta, se_col = cfg$se,
    effect_allele_col = cfg$ea, other_allele_col = cfg$oa,
    eaf_col = cfg$eaf, pval_col = cfg$p)
  unlink(tmp); out
}

all_res <- list(); all_het <- list(); all_plt <- list(); all_str <- list()
all_presso <- list(); all_presso_snp <- list()

run_presso <- function(dat, label, cell) {

  n_snp <- nrow(dat)
  base  <- data.table(
    trait = label, n_snps = n_snp, presso_run = FALSE,
    nb_distribution = PRESSO_NBDIST,
    outlier_resolution = n_snp / PRESSO_NBDIST,
    rss_obs = NA_real_, global_pval = NA_real_,
    global_pval_display = NA_character_, global_pval_at_floor = NA,
    n_outliers = NA_integer_, outlier_snps = NA_character_,
    beta_raw = NA_real_, se_raw = NA_real_, pval_raw = NA_real_,
    beta_corrected = NA_real_, se_corrected = NA_real_, pval_corrected = NA_real_,
    distortion_pval = NA_real_, note = NA_character_)

  add_note <- function(msg) {
    cur <- base$note
    base[, note := if (is.na(cur)) msg else paste(cur, msg, sep = "; ")]
    invisible(NULL)
  }

  if (!has_presso) { base[, note := "MRPRESSO not installed"]; return(base) }
  if (n_snp < PRESSO_MIN_SNPS) {
    base[, note := sprintf("not run: %d SNPs < PRESSO_MIN_SNPS (%d)", n_snp, PRESSO_MIN_SNPS)]
    return(base)
  }


  presso_res <- n_snp / PRESSO_NBDIST
  if (presso_res > PRESSO_SIGTHRESH / 2) {
    msg <- sprintf("outlier-test resolution %.4f (= %d/%d) coarse vs threshold %.2f; raise PRESSO_NBDIST",
                   presso_res, n_snp, PRESSO_NBDIST, PRESSO_SIGTHRESH)
    logmsg("  %s: %s", label, msg)
    add_note(msg)
  }

  df <- data.frame(
    beta.exposure = dat$beta.exposure, beta.outcome = dat$beta.outcome,
    se.exposure   = dat$se.exposure,   se.outcome   = dat$se.outcome)

  set.seed(PRESSO_SEED)
  pr <- tryCatch(
    mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure",
              SdOutcome = "se.outcome", SdExposure = "se.exposure",
              OUTLIERtest = TRUE, DISTORTIONtest = TRUE, data = df,
              NbDistribution = PRESSO_NBDIST, SignifThreshold = PRESSO_SIGTHRESH),
    error = function(e) { logmsg("  %s: MR-PRESSO error: %s", label, conditionMessage(e)); NULL })
  if (is.null(pr)) { base[, note := "MR-PRESSO errored"]; return(base) }

  gt     <- pr$`MR-PRESSO results`$`Global Test`
  gp_raw <- as.character(gt$Pvalue)   # may be "<1e-04" at the simulation floor
  gp_num <- suppressWarnings(as.numeric(gp_raw))

  base[, `:=`(presso_run          = TRUE,
              rss_obs             = as.numeric(gt$RSSobs),
              global_pval         = gp_num,
              global_pval_display = gp_raw,
              global_pval_at_floor = is.na(gp_num) && !is.na(gp_raw) &&
                                     grepl("^<", trimws(gp_raw)))]

  if (isTRUE(base$global_pval_at_floor)) {
    base[, global_pval := 1 / PRESSO_NBDIST]
    add_note(sprintf("global p at simulation floor, reported as '%s'; global_pval set to upper bound 1/%d",
                     gp_raw, PRESSO_NBDIST))
  } else if (is.na(gp_num) && !is.na(gp_raw)) {
    add_note(paste0("global p unparseable, reported as '", gp_raw, "'"))
  }

  mt <- pr$`Main MR results`
  raw <- mt[mt$`MR Analysis` == "Raw", ]
  cor <- mt[mt$`MR Analysis` == "Outlier-corrected", ]
  if (nrow(raw)) base[, `:=`(beta_raw = raw$`Causal Estimate`, se_raw = raw$Sd,
                             pval_raw = raw$`P-value`)]
  if (nrow(cor) && !is.na(cor$`Causal Estimate`))
    base[, `:=`(beta_corrected = cor$`Causal Estimate`, se_corrected = cor$Sd,
                pval_corrected = cor$`P-value`)]

  idx <- pr$`MR-PRESSO results`$`Distortion Test`$`Outliers Indices`
  if (!is.null(idx) && length(idx) && !identical(idx, "No significant outliers")) {
    idx <- as.integer(idx)
    base[, `:=`(n_outliers = length(idx),
                outlier_snps = paste(dat$SNP[idx], collapse = ";"),
                distortion_pval = suppressWarnings(
                  as.numeric(pr$`MR-PRESSO results`$`Distortion Test`$Pvalue)))]
  } else {
    base[, n_outliers := 0L]
  }

  ot <- pr$`MR-PRESSO results`$`Outlier Test`
  if (!is.null(ot) && nrow(ot) == n_snp) {
    snp_dt <- as.data.table(ot)
    snp_dt[, `:=`(trait = label, SNP = dat$SNP)]
    all_presso_snp[[label]] <<- snp_dt
    fwrite(snp_dt, file.path(cell, "mrpresso_outlier_test.tsv"), sep = "\t")
  }

  base
}

for (tn in names(traits)) {
  cfg <- traits[[tn]]
  out_dat <- tryCatch(read_trait_outcome(cfg, exp_dat$SNP), error = function(e) NULL)
  if (is.null(out_dat)) { logmsg("  %s: no overlapping SNPs", tn); next }
  out_dat$outcome <- cfg$label

  dat   <- harmonise_data(exp_dat, out_dat, action = 2)   # drops unresolved palindromes
  dat   <- dat[dat$mr_keep, ]
  n_snp <- nrow(dat)
  meanF <- if (n_snp > 0) mean((dat$beta.exposure / dat$se.exposure)^2) else NA_real_
  all_str[[tn]] <- data.table(trait = cfg$label, p_threshold = pthr, n_snps = n_snp, mean_F = meanF)
  if (n_snp < MIN_SNPS) { logmsg("  %s: %d SNPs (<%d) skipped", tn, n_snp, MIN_SNPS); next }

  mr_raw <- mr(dat, method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))
  res <- as.data.table(mr_raw); res[, `:=`(trait = cfg$label, p_threshold = pthr)]
  all_res[[tn]] <- res

  het <- as.data.table(mr_heterogeneity(dat, method_list = "mr_ivw"))  # IVW Cochran's Q only
  if (nrow(het)) { het[, trait := cfg$label]; all_het[[tn]] <- het }

  plt <- as.data.table(mr_pleiotropy_test(dat))                         # MR-Egger intercept
  if (nrow(plt)) { plt[, trait := cfg$label]; all_plt[[tn]] <- plt }

  cell <- file.path(outdir, "per_trait", tn)
  dir.create(cell, recursive = TRUE, showWarnings = FALSE)

  pres <- run_presso(dat, cfg$label, cell)
  all_presso[[tn]] <- pres
  if (isTRUE(pres$presso_run)) {
    logmsg("  %s: MR-PRESSO global p = %s, outliers = %s (n_snps = %d)",
           tn, format(pres$global_pval), format(pres$n_outliers), n_snp)
  } else {
    logmsg("  %s: MR-PRESSO skipped (%s)", tn, pres$note)
  }
  fwrite(dat, file.path(cell, "harmonised.tsv"), sep = "\t")
  single <- mr_singlesnp(dat);   fwrite(single, file.path(cell, "single_snp.tsv"),  sep = "\t")
  loo    <- mr_leaveoneout(dat); fwrite(loo,    file.path(cell, "leaveoneout.tsv"), sep = "\t")
  if (make_plots) {
    pp <- function(fn, p, w=7, h=6) tryCatch({ pdf(file.path(cell, fn), width=w, height=h); print(p); dev.off() },
                                             error = function(e) { try(dev.off(), silent = TRUE); NULL })
    pp("scatter.pdf",     mr_scatter_plot(mr_raw, dat)[[1]])
    pp("leaveoneout.pdf", mr_leaveoneout_plot(loo)[[1]], h = 8)
    pp("funnel.pdf",      mr_funnel_plot(single)[[1]])
  }
  logmsg("  %s: %d SNPs, mean F = %.1f", tn, n_snp, meanF)
}

if (length(all_res)) {
  res_dt <- rbindlist(all_res, fill = TRUE)
  res_dt[method == "Inverse variance weighted", fdr_bh := p.adjust(pval, "BH")]
  fwrite(res_dt, file.path(outdir, "reverse_mr_results.tsv"), sep = "\t")
}
if (length(all_het)) fwrite(rbindlist(all_het, fill=TRUE), file.path(outdir,"reverse_mr_heterogeneity_ivwQ.tsv"), sep="\t")
if (length(all_plt)) fwrite(rbindlist(all_plt, fill=TRUE), file.path(outdir,"reverse_mr_pleiotropy_egger.tsv"),   sep="\t")
if (length(all_str)) fwrite(rbindlist(all_str, fill=TRUE), file.path(outdir,"reverse_mr_instrument_strength.tsv"),sep="\t")
if (length(all_presso)) {
  presso_dt <- rbindlist(all_presso, fill = TRUE)
  fwrite(presso_dt, file.path(outdir, "reverse_mr_presso.tsv"), sep = "\t")
  cat("\n--- MR-PRESSO ---\n")
  print(presso_dt[, .(trait, n_snps, global_pval_display, global_pval_at_floor,
                      n_outliers, pval_raw, pval_corrected, note)])
}
if (length(all_presso_snp))
  fwrite(rbindlist(all_presso_snp, fill=TRUE), file.path(outdir,"reverse_mr_presso_outlier_test.tsv"), sep="\t")

writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
logmsg("Done. Results in %s", outdir)
