#!/usr/bin/env Rscript
# Compare global elastic-net ranking with the current BLUP localization.
# All ranking/tuning uses outer-training participants. Only top-K variance
# components are estimated in the untouched outer-test fold. Reuse current
# full-proteome reference fits; do not rebuild their protein spectra.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(TRUE)
if (length(args) != 2L) stop("Usage: fit.R RESULTS CODE")
results <- normalizePath(args[1])
code <- args[2]
package <- Sys.getenv("PD_EXPANDED_CODE_ROOT")
legacy <- file.path(package, "shared/legacy")
for (name in c("lowrank_multivariate_reml.R", "unbounded_lowrank_reml.R",
               "bivariate_unbounded_lowrank_reml_feature_blup.R")) {
  source(file.path(legacy, "core/model", name))
}
source(file.path(package, "03_localization/primary/localization_curve.R"))
source(file.path(package, "03_localization/secondary/alternative_ranking/elastic_net_helpers.R"))

# 1. Use exactly the current disease-specific covariates, protein data and
# five outer folds. Only the ranking changes relative to primary localization.
input <- readRDS(file.path(results, "04_prediction/primary/crossfit/model_inputs",
                          code, "baseline_incident_C0_C10.rds"))
proteins <- readRDS(input$canonical_X)
X <- proteins[input$canonical_row_index, , drop = FALSE]
rm(proteins); gc()
Y <- input$Y_cumulative
C <- input$C
fold <- as.integer(input$fold)
y <- input$D0_10
P <- ncol(X)
stopifnot(all(is.finite(X)), all(is.finite(C)), setequal(fold, 1:5))
primary <- file.path(results, "03_localization/primary/disease_fits", code)
reference <- fread(file.path(primary, "localization_fold_results.tsv"))
full <- fread(file.path(primary, "full_proteome_heldout_fits.tsv"))
calibration <- mean(full$Vp_full_heldout_obs)
K_values <- sort(unique(reference$K))
stopifnot(is.finite(calibration), calibration > 0, all(full$fit_ok))
output <- file.path(results, "03_localization/secondary/alternative_ranking/fits", code)
dir.create(output, recursive = TRUE, showWarnings = FALSE)
if (file.exists(file.path(output, "COMPLETE"))) quit(save = "no")
alpha_grid <- c(0, .025, .05, .1, .2, .35, .5, .7, .9)

for (outer in 1:5) {
  fold_file <- file.path(output, paste0("fold", outer, ".tsv"))
  if (file.exists(fold_file)) next
  train <- which(fold != outer)
  test <- which(fold == outer)

  # 2. Use the original REML-fixed ridge penalty, P * Ve / Vp. Persist the
  # small fitted covariance summary so downstream comparisons can reuse it.
  covariance_file <- file.path(output, paste0("training_covariance_fold", outer, ".rds"))
  if (file.exists(covariance_file)) {
    covariance <- readRDS(covariance_file)
  } else {
    spectrum <- readRDS(file.path(results, "shared/protein_spectra", code,
                                 paste0("training80_fold", outer, ".rds")))
    fitted <- fit_bivariate_unbounded_feature_blup_from_spectrum(
      Y[train, , drop = FALSE], X[train, , drop = FALSE], C[train, , drop = FALSE],
      spectrum = spectrum, maxit = 4000L, metadata = list(code = code))
    stopifnot(isTRUE(fitted$fit$fit_ok))
    covariance <- list(Vp = fitted$component_variance_incident_coefficient,
                       Ve = fitted$residual_variance_incident,
                       fit_ok = fitted$fit$fit_ok, nll = fitted$fit$nll)
    saveRDS(covariance, covariance_file)
    rm(spectrum, fitted); gc()
  }
  stopifnot(covariance$Vp > 0, covariance$Ve > 0)
  ridge <- P * covariance$Ve / covariance$Vp

  # 3. Select alpha by five inner folds, with the original deterministic
  # seeds. Each inner split estimates covariate projections on training only.
  inner <- make_inner_folds(length(train), 5L,
    as.integer(20260910 + 1009L * outer + 7919L * sum(utf8ToInt(code))))
  losses <- numeric(length(alpha_grid))
  for (validation in 1:5) {
    tr <- train[inner != validation]
    va <- train[inner == validation]
    residual <- residualize_train_validation(X[tr, , drop = FALSE], y[tr], C[tr, , drop = FALSE],
      X[va, , drop = FALSE], y[va], C[va, , drop = FALSE])
    for (j in seq_along(alpha_grid)) {
      enet <- fit_enet_fixed_l2(residual$Xtr, residual$ytr, alpha_grid[j], ridge, 1e-8, 100000L)
      losses[j] <- losses[j] + sum((residual$yva - residual$Xva %*% enet$beta)^2)
    }
  }
  selected <- order(losses, alpha_grid)[1]
  q <- qr(C[train, , drop = FALSE])
  enet <- fit_enet_fixed_l2(qr.resid(q, X[train, , drop = FALSE]),
    qr.resid(q, y[train]), alpha_grid[selected], ridge, 1e-8, 100000L)
  ranking <- data.table(protein = colnames(X), beta = enet$beta)
  ranking[, absolute_beta := abs(beta)]
  setorder(ranking, -absolute_beta, protein)
  fwrite(ranking, file.path(output, paste0("ranking_fold", outer, ".tsv")), sep = "\t")
  fwrite(data.table(alpha = alpha_grid, validation_SSE = losses,
    selected = seq_along(alpha_grid) == selected, ridge_unscaled = ridge),
    file.path(output, paste0("tuning_fold", outer, ".tsv")), sep = "\t")

  # 4. Evaluate top-K kernels in the outer-test fold with the primary REML
  # model and normalization. Invalid fits stay explicit and prevent promotion.
  estimates <- rbindlist(lapply(K_values, function(K) {
    columns <- match(head(ranking$protein, K), colnames(X))
    fit <- fit_bivariate_unbounded_feature_blup(Y[test, , drop = FALSE],
      X[test, columns, drop = FALSE], C[test, , drop = FALSE], denominator = K,
      maxit = 4000L, metadata = list(code = code, analysis = "global_enet_localization"))
    stopifnot(isTRUE(fit$fit$fit_ok))
    data.table(code = code, fold = outer, K = K, N_test = length(test),
      Vp_topK_obs = fit$component_variance_incident_coefficient,
      Vp_full_heldout_obs = full$Vp_full_heldout_obs[match(outer, full$fold)],
      Vp_full_calibration_obs = calibration,
      localization_ratio_calibrated = fit$component_variance_incident_coefficient / calibration,
      fit_ok = fit$fit$fit_ok)
  }))
  fwrite(estimates, paste0(fold_file, ".tmp"), sep = "\t")
  stopifnot(file.rename(paste0(fold_file, ".tmp"), fold_file))
}

# 5. Apply the identical increasing isotonic post-processing to both rankings.
all_folds <- rbindlist(lapply(1:5, function(f) fread(file.path(output, paste0("fold", f, ".tsv")))))
curve <- make_weighted_localization_curve(all_folds, P)
fwrite(all_folds, file.path(output, "localization_fold_results.tsv"), sep = "\t")
fwrite(curve, file.path(output, "localization_curve.tsv"), sep = "\t")
writeLines("Current-design global elastic net; REML-fixed L2; five inner folds; outer-test REML.",
           file.path(output, "COMPLETE"))
