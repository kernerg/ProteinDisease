#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

# ============================================================
# Validate the finalized output set for one disease
# ============================================================
# Final design:
#   - PRIMARY full-proteome bivariate PDV (k=0)
#   - PRIMARY full-proteome trivariate temporal model (k=0)
#   - secondary cumulative PPC1:k removal/fixed-addback architecture grid
#   - secondary k=MAX_PPC fixed-addback decomposition
#   - 21-model cumulative prediction grid
#   - localization at k=0 and k=1

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript fresh_build/check_results.R PACKAGE_ROOT E11")
}

package_root <- normalizePath(args[1])
code <- args[2]
source(file.path(package_root, "config.R"))

cat("============================================================\n")
cat("Check finalized results: ", code, "\n", sep = "")
cat("============================================================\n")

check_main_model <- function(key, temporal = FALSE) {
  result_dir <- file.path(OUTROOT, "model_fits", code, key)
  fit_file <- file.path(result_dir, "fit.rds")
  summary_file <- file.path(result_dir, "summary.tsv")
  stopifnot(file.exists(fit_file), file.exists(summary_file))
  fit <- readRDS(fit_file)
  summary <- fread(summary_file)
  stopifnot(
    isTRUE(fit$fit_ok),
    fit$convergence == 0L,
    is.finite(fit$nll),
    nrow(summary) == 1L,
    all(is.finite(fit$Sigma_P)),
    all(is.finite(fit$Sigma_E))
  )
  if (!temporal) {
    stopifnot(is.finite(summary$PDV_liability))
  } else {
    stopifnot(is.finite(summary$PDV_0to5), is.finite(summary$PDV_5to10))
  }
  cat("Main PDV model OK: ", key, "\n", sep = "")
}

# 1. Primary full-K 0-10y and temporal models
check_main_model("bivariate_full_k00", temporal = FALSE)
check_main_model("trivariate_full_k00", temporal = TRUE)

# 2. Secondary cumulative PPC1:k architecture grid and k=MAX_PPC fixed-addback decomposition
cum_file <- file.path(
  PPC_AXES_OUTROOT, "cumulative", code, "cumulative_removal_addback.tsv"
)
stopifnot(file.exists(cum_file))
cum <- fread(cum_file)
stopifnot(
  nrow(cum) == MAX_PPC + 1L,
  setequal(as.integer(cum$k), 0:MAX_PPC),
  !anyDuplicated(cum$k),
  all(is.finite(cum$pi2_full_reference)),
  all(is.finite(cum$pi2_removed_only)),
  all(is.finite(cum$pi2_reincorporated)),
  all(cum$removed_fit_ok %in% TRUE),
  all(cum$fixed_fit_ok %in% TRUE)
)
stopifnot(file.exists(file.path(PPC_AXES_OUTROOT, "cumulative", code, "COMPLETE")))
cat("Cumulative PPC1:k PDV grid OK: k=0..", MAX_PPC, "\n", sep = "")

hybrid_dir <- file.path(PPC_AXES_OUTROOT, "hybrid_default", code)
hybrid_summary <- fread(file.path(hybrid_dir, "summary.tsv"))
hybrid_axes <- fread(file.path(hybrid_dir, "individual_PPC_contributions.tsv"))
hybrid_cum <- fread(file.path(hybrid_dir, "cumulative_PPC_contributions.tsv"))
stopifnot(
  nrow(hybrid_summary) == 1L,
  isTRUE(hybrid_summary$fit_ok[1]),
  as.integer(hybrid_summary$J_fixed[1]) == MAX_PPC,
  is.finite(hybrid_summary$hybrid_total_PDV_liability[1]),
  nrow(hybrid_axes) == MAX_PPC,
  setequal(as.integer(hybrid_axes$PPC_number), seq_len(MAX_PPC)),
  nrow(hybrid_cum) == MAX_PPC,
  setequal(as.integer(hybrid_cum$k), seq_len(MAX_PPC)),
  file.exists(file.path(hybrid_dir, "COMPLETE"))
)
cat("PPC fixed-addback decomposition OK: PPC1-", MAX_PPC, " fixed + remainder random\n", sep = "")

# 3. Prediction: full + removal-only + fixed-addback for k=1..MAX_PPC
prediction_keys <- c(
  "full_k00",
  sprintf("residualized_k%02d", seq_len(MAX_PPC)),
  sprintf("residualized_plus_ppc_k%02d", seq_len(MAX_PPC))
)

for (key in prediction_keys) {
  result_dir <- file.path(PREDICTION_OUTROOT, "fits", code, key)
  summary <- fread(file.path(result_dir, "summary.tsv"))
  fold_metrics <- fread(file.path(result_dir, "fold_metrics.tsv"))
  stopifnot(
    nrow(summary) == 1L,
    nrow(fold_metrics) == PREDICTION_N_FOLDS,
    all(fold_metrics$optim_convergence == 0L),
    is.finite(summary$R2_obs_predictor),
    summary$R2_obs_predictor >= 0,
    summary$R2_obs_predictor <= 1,
    is.finite(summary$PDV_liability_current_if_available)
  )
}
cat("Prediction grid OK: ", length(prediction_keys), " models\n", sep = "")

# 4. Localization: full proteome k=0 + PPC1-residualized k=1
expected_k <- length(strsplit(LOCALIZATION_K_VALUES, ",", fixed = TRUE)[[1]])
for (k in 0:1) {
  localization_dir <- file.path(
    LOCALIZATION_OUTROOT,
    sprintf("standalone_remove_PPC1_to_%02d", k),
    code
  )
  localization_summary <- fread(file.path(localization_dir, "localization_summary.tsv"))
  curve <- fread(file.path(localization_dir, "localization_curve.tsv"))
  fold_results <- fread(file.path(localization_dir, "localization_fold_results.tsv"))
  bootstrap <- fread(file.path(localization_dir, "localization_fold_bootstrap.tsv"))
  setorder(curve, K)
  stopifnot(
    nrow(localization_summary) == 1L,
    is.finite(localization_summary$P50),
    localization_summary$P50 >= 0,
    localization_summary$P50 <= localization_summary$P_total,
    all(is.finite(curve$isotonic_ratio)),
    all(diff(curve$isotonic_ratio) >= -1e-10),
    nrow(fold_results) == expected_k * LOCALIZATION_N_FOLDS,
    nrow(bootstrap) == LOCALIZATION_BOOTSTRAP_REPS
  )
  cat("Localization k=", k, " OK: P50 = ", localization_summary$P50, "\n", sep = "")
}

cat("\nAll finalized outputs passed structural checks for ", code, ".\n", sep = "")
