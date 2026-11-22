#!/usr/bin/env Rscript
# Recover full-interval PDV using the exact original production geometry.
# A09 replay reproduced saved early/late PDV to5.6e-16. The faster spectral
# reconstruction did not reproduce those estimates sufficiently closely and
# is not used here. No correlation or jackknife model is rerun.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Usage: fit.R RESULTS ANALYSIS_BUNDLE CODE")
results <- normalizePath(args[1])
bundle <- readRDS(args[2])
code <- args[3]
stopifnot(code %in% bundle$codes)
package <- Sys.getenv("PD_EXPANDED_CODE_ROOT")
legacy <- file.path(package, "shared/legacy")
for (name in c("lowrank_multivariate_reml.R", "unbounded_lowrank_reml.R")) {
  source(file.path(legacy, "core/model", name))
}
output <- file.path(results, "06_temporal/secondary/estimator_agreement/fits")
dir.create(output, recursive = TRUE, showWarnings = FALSE)
destination <- file.path(output, paste0(code, ".tsv"))
if (file.exists(destination)) quit(save = "no")

# 1. Verify cohort, diagnoses, and the already fitted primary calibration.
# Covariates are taken from the exact full-cohort disease-specific input.
input <- readRDS(file.path(results, "04_prediction/primary/crossfit/model_inputs",
                          code, "baseline_incident_C0_C10.rds"))
raw <- bundle$Y[[code]]
stopifnot(identical(as.character(input$eid), as.character(bundle$eid)),
          all(raw[, c(1, 3)] == input$Y_cumulative))
colnames(raw) <- c("C0", "C5", "C10")
C <- input$C
q <- qr(C)
reference <- fread(file.path(results, "06_temporal/primary/interval_components/fits",
                              paste0(code, "_00.tsv")))
scale <- fread(file.path(results, "02_pdv/primary/disease_fits", paste0(code, "_00.tsv")))
stopifnot(nrow(reference) == 1L, nrow(scale) == 1L)

# Reproduce the original production geometry exactly for this diagnostic.
source(file.path(legacy, "workflow/secondary/medication_adjustment/common.R"))
source(file.path(package, "shared/design.R"))
m <- fread(file.path(results, "selected_pooled_class_members.tsv"), data.table=FALSE)
C <- expanded_design(bundle, m, code)$C
X <- readRDS(bundle$d$files$canonical_X)
F <- X[bundle$d$canonical_row_index,,drop=FALSE]/sqrt(bundle$d$full_kernel_denominator)
rm(X);gc()
g <- geometry(F,C)
rm(F);gc()
input_reml <- input_y(g,raw)
input_reml$metadata$traits <- colnames(raw)
lambda <- g$lambda
projection_error <- 0
q <- g$qrC
fit <- fit_trivariate_unbounded_lowrank_reml(input_reml, maxit = 4000L)
stopifnot(isTRUE(fit$fit$fit_ok),
          identical(colnames(fit$input_interval$Z), c("D0_5", "D5_10", "C0")))
trace <- sum(lambda) / g$ne
early <- fit$fit$Sigma_P[1, 1] * trace * scale$early_factor
late <- fit$fit$Sigma_P[2, 2] * trace * scale$late_factor
error <- max(abs(c(early - reference$early, late - reference$late)))
# Keep numerical evidence before stopping, so a failed agreement check is
# diagnosable without silently weakening the criterion.
diagnostic <- data.table(code = code, early = early, late = late,
  reference_early = reference$early, reference_late = reference$late,
  max_absolute_error = error, kernel_trace = trace, effective_N = nrow(C) - q$rank)
fwrite(diagnostic, file.path(output, paste0(code, "_agreement_diagnostic.tsv")), sep = "\t")
# Stop rather than promote a different fit as the original temporal model.
if (!is.finite(error) || error >= 1e-4) {
  saveRDS(list(input = input_reml, fit = fit$fit,
               primary_scale = scale, reference = reference),
          file.path(output, paste0(code, "_rejected_fit.rds")))
  stop("Recovered interval estimates did not reproduce saved values; see diagnostic files.")
}

# 4. The variance of early + late incidence includes their covariance.
# Convert this full-interval contrast with its own primary liability factor.
full <- sum(fit$fit$Sigma_P[1:2, 1:2]) * trace * scale$full_factor
result <- data.table(code = code, full_interval_PDV = full, early = early, late = late,
                     reference_max_error = error, spectrum_projection_error = projection_error,
                     fit_ok = fit$fit$fit_ok)
stopifnot(all(is.finite(c(full, early, late))))
fwrite(result, paste0(destination, ".tmp"), sep = "\t")
stopifnot(file.rename(paste0(destination, ".tmp"), destination))
