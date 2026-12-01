library(data.table)

# =========================
# paths
# =========================
base_dir <- "/sc/arion/scratch/asgelz01"
prs_dir  <- "/sc/arion/work/asgelz01/PRS_scores"
out_dir  <- file.path(base_dir, "ptdt_pooled")

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# =========================
# input files
# =========================
trio_files <- list(
  EUR = file.path(base_dir, "eur_ptdt_trios.txt"),
  AFR = file.path(base_dir, "afr_ptdt_trios.txt"),
  AMR = file.path(base_dir, "amr_ptdt_trios.txt")
)

fam_files <- list(
  EUR = file.path(base_dir, "eur_ptdt_only.fam"),
  AFR = file.path(base_dir, "afr_ptdt_only.fam"),
  AMR = file.path(base_dir, "amr_ptdt_only.fam")
)

traits <- c("MG", "BW", "GD", "GestDuration", "Rubella", "TBI")

# =========================
# helper: read .sscore
# =========================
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

  dt[, .(IID, PRS = get(score_col))]
}

# =========================
# helper: safe bind
# =========================
safe_rbind <- function(x) {
  x <- x[!vapply(x, is.null, logical(1))]
  if (length(x) == 0) return(data.table())
  rbindlist(x, use.names = TRUE, fill = TRUE)
}

# =========================
# main loop
# =========================
for (trait in traits) {

  cat("========================================\n")
  cat("Preparing POOLED ONE-PROBAND sensitivity files for trait:", trait, "\n")
  cat("========================================\n")

  pooled_trios_list <- list()
  pooled_fam_list   <- list()
  pooled_prs_list   <- list()

  # -------------------------
  # read and combine ancestries
  # -------------------------
  for (anc in names(trio_files)) {

    cat("  Reading ancestry:", anc, "\n")

    trios <- fread(trio_files[[anc]], header = FALSE)
    setnames(trios, c("FID", "PROBAND", "PAT", "MAT"))
    trios[, ancestry := anc]

    fam <- fread(fam_files[[anc]], header = FALSE)
    setnames(fam, c("FID", "IID", "PAT", "MAT", "SEX", "PHENO"))
    fam[, ancestry := anc]

    sscore_file <- file.path(prs_dir, paste0("PRS_", trait, "_", anc, ".sscore"))
    prs <- read_sscore(sscore_file)
    prs[, ancestry := anc]

    pooled_trios_list[[anc]] <- trios
    pooled_fam_list[[anc]]   <- fam
    pooled_prs_list[[anc]]   <- prs
  }

  trios_all <- rbindlist(pooled_trios_list, use.names = TRUE, fill = TRUE)
  fam_all   <- rbindlist(pooled_fam_list, use.names = TRUE, fill = TRUE)
  prs_all   <- rbindlist(pooled_prs_list, use.names = TRUE, fill = TRUE)

  # -------------------------
  # sensitivity step:
  # keep only one proband per family within ancestry
  # deterministic rule = first sorted proband within ancestry + FID
  # -------------------------
  setorder(trios_all, ancestry, FID, PROBAND)
  trios_keep <- trios_all[, .SD[1], by = .(ancestry, FID)]

  # -------------------------
  # create ancestry-specific keys
  # -------------------------
  trios_all[, PROBAND_KEY := paste(ancestry, PROBAND, sep = "::")]
  trios_all[, PAT_KEY     := paste(ancestry, PAT, sep = "::")]
  trios_all[, MAT_KEY     := paste(ancestry, MAT, sep = "::")]
  trios_all[, PAIR_KEY    := paste(ancestry, PAT, MAT, sep = "::")]

  trios_keep[, PROBAND_KEY := paste(ancestry, PROBAND, sep = "::")]
  trios_keep[, PAT_KEY     := paste(ancestry, PAT, sep = "::")]
  trios_keep[, MAT_KEY     := paste(ancestry, MAT, sep = "::")]
  trios_keep[, PAIR_KEY    := paste(ancestry, PAT, MAT, sep = "::")]

  fam_all[, IID_KEY := paste(ancestry, IID, sep = "::")]
  prs_all[, IID_KEY := paste(ancestry, IID, sep = "::")]

  # lookup maps
  pheno_map <- setNames(fam_all$PHENO, fam_all$IID_KEY)
  fid_map   <- setNames(fam_all$FID,   fam_all$IID_KEY)
  prs_map   <- setNames(prs_all$PRS,   prs_all$IID_KEY)
  prs_ids   <- prs_all$IID_KEY

  # full trio set used for sibling lookup
  children_by_pair <- split(trios_all$PROBAND_KEY, trios_all$PAIR_KEY)

  struct_list  <- vector("list", nrow(trios_keep))
  summary_list <- vector("list", nrow(trios_keep))
  keep_idx <- 0L

  # -------------------------
  # build pooled one-proband sensitivity structure
  # -------------------------
  for (i in seq_len(nrow(trios_keep))) {

    fid         <- as.character(trios_keep$FID[i])
    anc         <- as.character(trios_keep$ancestry[i])
    proband     <- as.character(trios_keep$PROBAND[i])
    pat         <- as.character(trios_keep$PAT[i])
    mat         <- as.character(trios_keep$MAT[i])

    proband_key <- as.character(trios_keep$PROBAND_KEY[i])
    pat_key     <- as.character(trios_keep$PAT_KEY[i])
    mat_key     <- as.character(trios_keep$MAT_KEY[i])
    pair_key    <- as.character(trios_keep$PAIR_KEY[i])

    # require trio members in PRS
    if (!(proband_key %in% prs_ids && pat_key %in% prs_ids && mat_key %in% prs_ids)) {
      next
    }

    # require proband to be affected
    if (is.na(pheno_map[proband_key]) || pheno_map[proband_key] != 2) {
      next
    }

    kids_keys <- sort(as.character(children_by_pair[[pair_key]]))
    sib_candidates_keys <- setdiff(kids_keys, proband_key)

    # unaffected siblings only
    unaff_sibs_keys <- sib_candidates_keys[
      sib_candidates_keys %in% prs_ids &
        !is.na(pheno_map[sib_candidates_keys]) &
        pheno_map[sib_candidates_keys] == 1
    ]
    unaff_sibs_keys <- sort(unaff_sibs_keys)

    chosen_sib_key <- if (length(unaff_sibs_keys) > 0) unaff_sibs_keys[1] else "NA"
    chosen_sib <- if (chosen_sib_key == "NA") "NA" else sub("^[^:]+::", "", chosen_sib_key)

    keep_idx <- keep_idx + 1L

    struct_list[[keep_idx]] <- data.table(
      familyID  = fid,
      probandID = proband,
      fatherID  = pat,
      motherID  = mat,
      siblingID = chosen_sib
    )

    summary_list[[keep_idx]] <- data.table(
      ancestry = anc,
      trait = trait,
      FID = fid,
      probandID = proband,
      fatherID = pat,
      motherID = mat,
      n_children_in_family = length(kids_keys),
      n_other_sibs = length(sib_candidates_keys),
      n_unaffected_sibs = length(unaff_sibs_keys),
      chosen_sibling = chosen_sib
    )
  }

  struct_dt  <- safe_rbind(struct_list[seq_len(keep_idx)])
  summary_dt <- safe_rbind(summary_list[seq_len(keep_idx)])

  if (nrow(struct_dt) == 0) {
    cat("  No valid pooled one-proband families found for trait:", trait, "\n\n")
    next
  }

  # -------------------------
  # build pooled PRS file
  # -------------------------
  summary_keys <- copy(summary_dt)
  summary_keys[, proband_key := paste(ancestry, probandID, sep = "::")]
  summary_keys[, father_key  := paste(ancestry, fatherID,  sep = "::")]
  summary_keys[, mother_key  := paste(ancestry, motherID,  sep = "::")]
  summary_keys[, sibling_key := fifelse(
    chosen_sibling == "NA",
    NA_character_,
    paste(ancestry, chosen_sibling, sep = "::")
  )]

  needed_ids <- unique(c(
    summary_keys$proband_key,
    summary_keys$father_key,
    summary_keys$mother_key,
    summary_keys$sibling_key[!is.na(summary_keys$sibling_key)]
  ))

  prs_dt <- data.table(
    IID_KEY = needed_ids,
    FID     = unname(fid_map[needed_ids]),
    PHENO   = unname(pheno_map[needed_ids]),
    PRS     = unname(prs_map[needed_ids])
  )

  prs_dt[, ancestry := sub("::.*$", "", IID_KEY)]
  prs_dt[, IID := sub("^[^:]+::", "", IID_KEY)]
  prs_dt <- prs_dt[, .(FID, IID, PHENO, PRS)]

  # -------------------------
  # write outputs
  # -------------------------
  fwrite(
    struct_dt,
    file = file.path(out_dir, paste0("structure_", trait, "_POOLED_oneproband.txt")),
    sep = "\t", quote = FALSE, na = "NA"
  )

  fwrite(
    prs_dt,
    file = file.path(out_dir, paste0("prs_", trait, "_POOLED_oneproband.txt")),
    sep = "\t", quote = FALSE, na = "NA"
  )

  fwrite(
    summary_dt,
    file = file.path(out_dir, paste0("sibling_summary_", trait, "_POOLED_oneproband.txt")),
    sep = "\t", quote = FALSE, na = "NA"
  )

  cat("  pooled one-proband families kept:", nrow(struct_dt), "\n")
  cat("  with unaffected sibling:", sum(struct_dt$siblingID != "NA"), "\n")
  cat("  ancestry breakdown:\n")
  print(summary_dt[, .N, by = ancestry][order(ancestry)])
  cat("\n")
}