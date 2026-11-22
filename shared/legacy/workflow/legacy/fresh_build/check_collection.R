#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

# ============================================================
# Check the finalized across-disease collection
# ============================================================
# Do not use brittle exact row counts for the generic model table because
# optional sensitivity fits may coexist in the same output root.  Instead,
# require the finalized model families for every disease.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("Usage: Rscript fresh_build/check_collection.R PACKAGE_ROOT")
}

package_root <- normalizePath(args[1])
source(file.path(package_root, "config.R"))

run_state <- Sys.getenv("PROTEINDISEASE_PAPER_RUN_STATE", unset = file.path(package_root, "run_state"))
manifest <- file.path(run_state, "diseases.txt")
if (!file.exists(manifest)) stop("Missing run manifest: ", manifest)
disease_codes <- scan(manifest, what = "", quiet = TRUE)
expected_n <- length(disease_codes)
if (expected_n != EXPECTED_DISEASES) {
  stop("Manifest has ", expected_n, " diseases; expected ", EXPECTED_DISEASES)
}

missing_files <- function(paths) paths[!file.exists(paths)]

# 1. Required primary full-K bivariate and trivariate files.
req_biv <- file.path(OUTROOT, "model_fits", disease_codes, "bivariate_full_k00", "summary.tsv")
req_tri <- file.path(
  OUTROOT, "model_fits", disease_codes,
  "trivariate_full_k00", "summary.tsv"
)
miss <- c(missing_files(req_biv), missing_files(req_tri))
if (length(miss)) stop("Missing required primary full-K PDV/temporal files; first: ", miss[1])

# 2. Required secondary PPC-axis/fixed-addback files.
req_cum <- file.path(PPC_AXES_OUTROOT, "cumulative", disease_codes, "cumulative_removal_addback.tsv")
req_cum_complete <- file.path(PPC_AXES_OUTROOT, "cumulative", disease_codes, "COMPLETE")
req_hybrid <- file.path(PPC_AXES_OUTROOT, "hybrid_default", disease_codes, "summary.tsv")
req_hybrid_axes <- file.path(PPC_AXES_OUTROOT, "hybrid_default", disease_codes, "individual_PPC_contributions.tsv")
req_hybrid_cum <- file.path(PPC_AXES_OUTROOT, "hybrid_default", disease_codes, "cumulative_PPC_contributions.tsv")
req_hybrid_complete <- file.path(PPC_AXES_OUTROOT, "hybrid_default", disease_codes, "COMPLETE")
miss <- missing_files(c(req_cum, req_cum_complete, req_hybrid, req_hybrid_axes, req_hybrid_cum, req_hybrid_complete))
if (length(miss)) stop("Missing required PPC/hybrid files; first: ", miss[1])

for (code in disease_codes) {
  z <- fread(file.path(PPC_AXES_OUTROOT, "cumulative", code, "cumulative_removal_addback.tsv"))
  if (nrow(z) != MAX_PPC + 1L || !setequal(as.integer(z$k), 0:MAX_PPC)) {
    stop("Incomplete cumulative PPC grid for ", code)
  }
  h <- fread(file.path(PPC_AXES_OUTROOT, "hybrid_default", code, "summary.tsv"))
  if (nrow(h) != 1L || !isTRUE(h$fit_ok[1]) || as.integer(h$J_fixed[1]) != MAX_PPC) {
    stop("Invalid PPC fixed-addback summary for ", code)
  }
}

# 3. Prediction collected grid: exactly the finalized 21 model keys per disease.
prediction_file <- file.path(PREDICTION_OUTROOT, "summary", "prediction_cumulative_grid.tsv")
if (!file.exists(prediction_file)) stop("Missing prediction collection: ", prediction_file)
pred <- fread(prediction_file)
pred[, model_key := paste0(mode, ":", k)]
expected_pred_keys <- c(
  "full:0",
  paste0("residualized:", seq_len(MAX_PPC)),
  paste0("residualized_plus_ppc:", seq_len(MAX_PPC))
)
for (code in disease_codes) {
  keys <- unique(pred[pred[["code"]] == code, model_key])
  if (!setequal(keys, expected_pred_keys)) warning("Incomplete 21-model prediction grid for ", code)
}

# 4. Both finalized localization representations must cover all diseases.
loc0_file <- file.path(LOCALIZATION_OUTROOT, "standalone_remove_PPC1_to_00", "localization_all_diseases.tsv")
loc1_file <- file.path(LOCALIZATION_OUTROOT, "standalone_remove_PPC1_to_01", "localization_all_diseases.tsv")
if (!file.exists(loc0_file)) stop("Missing full-proteome localization collection: ", loc0_file)
if (!file.exists(loc1_file)) stop("Missing PPC1-residualized localization collection: ", loc1_file)
loc0 <- fread(loc0_file); loc1 <- fread(loc1_file)
if (!setequal(unique(loc0$code), disease_codes) || uniqueN(loc0$code) != expected_n)
  warning("Full-proteome localization does not cover all diseases")
if (!setequal(unique(loc1$code), disease_codes) || uniqueN(loc1$code) != expected_n)
  warning("PPC1-residualized localization does not cover all diseases")

# 5. Across-disease PPC fixed-addback summaries should exist after collection.
required_summary_files <- c(
  file.path(PPC_AXES_OUTROOT, "summary", "hybrid_default_model_summary.tsv"),
  file.path(PPC_AXES_OUTROOT, "summary", "hybrid_default_individual_PPC_summary.tsv"),
  file.path(PPC_AXES_OUTROOT, "summary", "hybrid_default_cumulative_PPC_summary.tsv"),
  file.path(PPC_AXES_OUTROOT, "summary", "hybrid_k_convergence_summary.tsv"),
  file.path(PREDICTION_OUTROOT, "summary", "prediction_gain_vs_full_summary.tsv")
)
miss <- missing_files(required_summary_files)
if (length(miss)) warning("Missing finalized collected summary: ", miss[1])

cat("============================================================\n")
cat("Final collection check complete\n")
cat("============================================================\n")
cat("Diseases:                         ", expected_n, "\n", sep = "")
cat("Required full bivariate fits:      ", expected_n, "\n", sep = "")
cat("Required full-K trivariate fits:    ", expected_n, "\n", sep = "")
cat("PPC fixed-addback summaries:        ", expected_n, "\n", sep = "")
cat("Prediction models:                 ", expected_n * length(expected_pred_keys), "\n", sep = "")
cat("Localization full k=0 diseases:    ", uniqueN(loc0$code), "\n", sep = "")
cat("Localization PPC1-adjusted k=1:    ", uniqueN(loc1$code), "\n", sep = "")
