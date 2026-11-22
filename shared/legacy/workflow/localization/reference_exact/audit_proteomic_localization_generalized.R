#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(optparse)
})

BASE <- file.path(Sys.getenv("PD_AUXILIARY_RESULTS_ROOT"), "backup/reml/GCTA")
UKB  <- Sys.getenv("PD_UKB_ROOT")

opt <- parse_args(OptionParser(option_list = list(
  make_option("--ranking_method", type = "character", default = "global_blup"),
  make_option("--cluster_linkage", type = "character", default = "average"),
  make_option("--cluster_corr_threshold", type = "double", default = 0.1),
  make_option("--cluster_rank_metric", type = "character", default = "h2_obs"),
  make_option("--out_root", type = "character", default = file.path(BASE, "proteomic_localization_5fold_generalized")),
  make_option("--icd_list", type = "character", default = file.path(UKB, "code_data", "manuscript_target_ICDs_ge400_codes.txt")),
  make_option("--list_dir", type = "character", default = file.path(UKB, "code_data", "manuscript_analysis_availability")),
  make_option("--n_folds", type = "integer", default = 5L)
)))

threshold_tag <- function(x) gsub("\\.", "p", formatC(x, format = "f", digits = 3))
if (!(opt$cluster_linkage %in% c("average", "complete"))) stop("--cluster_linkage must be average or complete")
run_tag <- if (opt$ranking_method == "global_blup") {
  "global_blup"
} else if (opt$ranking_method == "global_enet") {
  "global_enet"
} else if (opt$ranking_method == "cluster_enet") {
  paste0("cluster_enet_", opt$cluster_linkage, "_absr", threshold_tag(opt$cluster_corr_threshold))
} else if (opt$ranking_method == "cluster_reml") {
  paste0("cluster_reml_", opt$cluster_linkage, "_absr", threshold_tag(opt$cluster_corr_threshold), "_", opt$cluster_rank_metric)
} else {
  stop("--ranking_method must be global_blup, global_enet, cluster_enet, or legacy cluster_reml")
}

valid_nonempty <- function(f) {
  length(f) == 1L && !is.na(f) && file.exists(f) && is.finite(file.info(f)$size) && file.info(f)$size > 0
}

safe_read <- function(f) {
  if (!valid_nonempty(f)) return(NULL)
  tryCatch(fread(f, showProgress = FALSE), error = function(e) NULL)
}

if (!file.exists(opt$icd_list)) stop("Missing ICD list: ", opt$icd_list)
dir.create(opt$list_dir, recursive = TRUE, showWarnings = FALSE)

codes <- unique(as.character(fread(opt$icd_list, header = FALSE)[[1]]))
codes <- codes[grepl("^[A-Z][0-9]{2}$", codes)]

check_one <- function(code) {
  d <- file.path(opt$out_root, run_tag, code)
  files <- list(
    summary = file.path(d, "localization_summary.tsv"),
    calibration = file.path(d, "localization_calibration.tsv"),
    heldout = file.path(d, "full_proteome_heldout_fits.tsv"),
    folds = file.path(d, "localization_fold_results.tsv"),
    curve = file.path(d, "localization_curve.tsv"),
    bootstrap = file.path(d, "localization_fold_bootstrap.tsv")
  )

  missing_files <- names(files)[!vapply(files, valid_nonempty, logical(1))]
  S <- safe_read(files$summary)
  H <- safe_read(files$heldout)
  F <- safe_read(files$folds)
  C <- safe_read(files$curve)
  B <- safe_read(files$bootstrap)

  summary_ok <- !is.null(S) && nrow(S) >= 1L && "P50" %in% names(S) && any(is.finite(as.numeric(S$P50)))
  heldout_ok <- !is.null(H) && "fold" %in% names(H) && uniqueN(H$fold) == opt$n_folds
  folds_ok <- !is.null(F) && all(c("fold", "K") %in% names(F)) && uniqueN(F$fold) == opt$n_folds && uniqueN(F$K) > 0L
  boot_ok <- !is.null(B) && nrow(B) > 0L && "P50" %in% names(B)

  curve_ok <- FALSE
  if (!is.null(C) && all(c("K", "isotonic_ratio") %in% names(C))) {
    setorder(C, K)
    y <- as.numeric(C$isotonic_ratio)
    curve_ok <- nrow(C) >= 2L &&
      isTRUE(all(diff(y[is.finite(y)]) >= -1e-10)) &&
      any(C$K == 0 & abs(C$isotonic_ratio) < 1e-8) &&
      any(abs(C$isotonic_ratio - 1) < 1e-8)
  }

  ranking_files <- file.path(d, paste0("protein_ranking_fold", seq_len(opt$n_folds), ".tsv"))
  ranking_ok <- all(vapply(ranking_files, valid_nonempty, logical(1)))

  cluster_ok <- TRUE
  if (opt$ranking_method == "cluster_enet") {
    cluster_files <- file.path(d, paste0("cluster_enet_training_effects_fold", seq_len(opt$n_folds), ".tsv"))
    cluster_ok <- valid_nonempty(file.path(d, "cluster_assignment_used.tsv")) &&
      all(vapply(cluster_files, valid_nonempty, logical(1)))
  } else if (opt$ranking_method == "cluster_reml") {
    cluster_files <- file.path(d, paste0("cluster_ranking_fold", seq_len(opt$n_folds), ".tsv"))
    cluster_ok <- valid_nonempty(file.path(d, "cluster_assignment_used.tsv")) &&
      all(vapply(cluster_files, valid_nonempty, logical(1)))
  }

  enet_ok <- TRUE
  if (opt$ranking_method %in% c("global_enet", "cluster_enet")) {
    tuning_files <- file.path(d, paste0("enet_alpha_tuning_fold", seq_len(opt$n_folds), ".tsv"))
    cv_files <- file.path(d, paste0("enet_alpha_cv_fold", seq_len(opt$n_folds), ".tsv"))
    enet_ok <- all(vapply(tuning_files, valid_nonempty, logical(1))) &&
      all(vapply(cv_files, valid_nonempty, logical(1)))
  }

  ok <- length(missing_files) == 0L && summary_ok && heldout_ok && folds_ok && curve_ok && boot_ok && ranking_ok && cluster_ok && enet_ok
  data.table(
    code = code,
    ranking_method = opt$ranking_method,
    cluster_linkage = if (opt$ranking_method %in% c("cluster_enet", "cluster_reml")) opt$cluster_linkage else NA_character_,
    cluster_corr_threshold = if (opt$ranking_method %in% c("cluster_enet", "cluster_reml")) opt$cluster_corr_threshold else NA_real_,
    run_tag = run_tag,
    complete = ok,
    missing_files = paste(missing_files, collapse = ","),
    summary_ok = summary_ok,
    heldout_ok = heldout_ok,
    fold_results_ok = folds_ok,
    curve_ok = curve_ok,
    bootstrap_ok = boot_ok,
    ranking_ok = ranking_ok,
    cluster_outputs_ok = cluster_ok,
    enet_outputs_ok = enet_ok
  )
}

A <- rbindlist(lapply(codes, check_one), fill = TRUE)

stamp <- paste0("proteomic_localization_audit_", run_tag)
audit_file <- file.path(opt$list_dir, paste0(stamp, ".tsv"))
missing_file <- file.path(opt$list_dir, paste0("ICDs_missing_", stamp, ".txt"))

fwrite(A, audit_file, sep = "\t")
fwrite(A[complete == FALSE, .(code)], missing_file, sep = "\t", col.names = FALSE)

cat("Run tag: ", run_tag, "\n", sep = "")
cat("Master ICDs: ", nrow(A), "\n", sep = "")
cat("Complete: ", sum(A$complete), "\n", sep = "")
cat("Missing/incomplete: ", sum(!A$complete), "\n", sep = "")
cat("Audit: ", audit_file, "\n", sep = "")
cat("Missing list: ", missing_file, "\n", sep = "")
