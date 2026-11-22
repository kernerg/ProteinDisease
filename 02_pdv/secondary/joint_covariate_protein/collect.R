#!/usr/bin/env Rscript
# Recover the joint observed-scale decomposition from saved bivariate REML fits.
# This is a first-order liability-scale diagnostic, not a new threshold GLMM.
# Usage: Rscript collect.R imputed_settings.R output_directory marginal_helper.R
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L)
configuration <- new.env()
sys.source(args[1], configuration)
settings <- configuration$settings
source(settings$shared_helpers)
load_backend(settings)
source(args[3])
output <- args[2]
if (file.exists(file.path(output, 'COMPLETE'))) stop('Completed output exists; choose a new directory.')
dir.create(output, recursive=TRUE, showWarnings=FALSE)

# 1. Use the same participants, imputed covariates and targeted medication
# classes as the completed exposure-sensitivity fits. Source inputs are read-only.
a <- readRDS(settings$analysis_bundle)
members <- fread(settings$medication_members, data.table=FALSE)
matched <- fread(settings$matched_diseases)$code
reference_cpdv <- fread(file.path(settings$output_directory, 'CPDV_disease.tsv'))
flags <- fread(file.path(settings$output_directory, 'zero_case_categories.tsv'))
flagged_codes <- unique(flags$code)
rows <- vector('list', length(a$codes))

for (i in seq_along(a$codes)) {
  code <- a$codes[i]
  design <- expanded_design(a, members, code)
  C <- design$C
  raw <- a$Y[[code]]
  y <- raw[,3] - raw[,1]
  N <- length(y)
  q <- qr(C)
  stopifnot(q$rank == ncol(C), '(Intercept)' %in% colnames(C))

  # 2. Reuse the fitted covariance parameters: no protein matrix or kernel
  # decomposition needs to be rebuilt. The stored fit uses incidence first.
  saved <- readRDS(file.path(settings$output_directory, 'pdv_fits', paste0(code, '_full.rds')))
  point <- fread(file.path(settings$output_directory, 'pdv_fits', paste0(code, '_full.tsv')))
  stopifnot(identical(saved$columns, colnames(C)), isTRUE(saved$fit$fit_ok),
            N == point$N, sum(y) == point$n_incident)

  # 3. The protein kernel was projected off C. Consequently K*C=0, and GLS
  # fixed-effect estimates equal OLS estimates even in the joint bivariate fit
  # (both phenotypes use the same C). This recovers the actual fixed part of
  # that Gaussian working model; it does not fit a covariate-only threshold model.
  coefficients <- qr.coef(q, y)
  fixed_score <- drop(C %*% coefficients)
  residual <- y - fixed_score
  orthogonality <- max(abs(crossprod(C, residual))) /
    max(1, sqrt(sum(C^2) * sum(residual^2)))
  stopifnot(orthogonality < 1e-10)
  fixed_observed_raw <- mean((fixed_score - mean(fixed_score))^2)

  # 4. Correct the fitted fixed-score variance for estimation noise. With
  # a kernel orthogonal to C, only the residual covariance contributes noise
  # in this subspace. Centering removes the intercept degree of freedom.
  residual_observed <- saved$fit$Sigma_E[1,1]
  fixed_bias <- residual_observed * (q$rank - 1L) / N
  fixed_observed <- fixed_observed_raw - fixed_bias
  # The saved PDV is the kernel-scaled protein variance times its conditional
  # calibration factor. Dividing by that factor recovers the observed variance.
  protein_observed <- point$PDV / point$factor
  stopifnot(is.finite(protein_observed), residual_observed > 0)

  # 5. Put BOTH contributions through one marginal interval conversion.
  # For p=observed incidence and marginal derivative D, a variance component
  # v maps to v/D^2. This is the variance form of the prediction-r2 multiplier
  # p*(1-p)/D^2. It is an approximation, not a full joint latent likelihood.
  p <- mean(y)
  multiplier <- marginal_interval_prediction_multiplier(sum(raw[,1]), sum(y), N)
  variance_multiplier <- multiplier / (p * (1-p))
  clinical_total <- fixed_observed * variance_multiplier
  protein_total <- protein_observed * variance_multiplier
  available_residual_liability <- 1 - clinical_total
  comparable <- available_residual_liability > 0
  ratio_from_joint <- if (comparable) protein_total / available_residual_liability else NA_real_

  # 6. Compare with INDEPENDENTLY calibrated threshold CPDV and residual PDV.
  # Agreement is an empirical diagnostic. Disagreement can arise because
  # marginal first-order calibration and conditional threshold calibration
  # are different approximations; it does not refute the algebraic identity.
  index_variance <- mean((saved$calibration$b[,1] - mean(saved$calibration$b[,1]))^2)
  threshold_cpdv <- index_variance / (1 + index_variance)
  current_code <- code
  threshold_reference <- reference_cpdv[code == current_code & design == 'full' & year == 0]$CPDV
  stopifnot(length(threshold_reference) == 1L, abs(threshold_reference-threshold_cpdv) < 1e-10)
  rows[[i]] <- data.table(
    code=code, N=N, n_incident=sum(y), n_covariates=q$rank,
    clinical_observed_uncorrected=fixed_observed_raw,
    clinical_observed_noise_correction=fixed_bias,
    clinical_observed=fixed_observed, protein_observed=protein_observed,
    residual_observed=residual_observed,
    joint_clinical_total=clinical_total, joint_protein_total=protein_total,
    implied_remaining_total=1-clinical_total-protein_total,
    joint_implied_residual_PDV=ratio_from_joint,
    separately_calibrated_residual_PDV=point$PDV,
    separately_calibrated_CPDV=threshold_cpdv,
    residual_PDV_difference=ratio_from_joint-point$PDV,
    CPDV_difference=clinical_total-threshold_cpdv,
    ratio_denominator_positive=comparable,
    threshold_separation_flag=code %in% flagged_codes,
    projection_error=orthogonality,
    calibration='Marginal interval, total liability; Gaussian working-model diagnostic')
}
disease <- rbindlist(rows)
fwrite(disease, file.path(output, 'disease_components.tsv'), sep='\t')

# 7. Weighted means are means of disease-level estimands. Aggregate ratios
# use ratios of matched weighted means, never an average of disease ratios.
sets <- list(all_125=a$codes, matched_26=matched,
             without_separation=setdiff(a$codes, flagged_codes))
metrics <- c('joint_clinical_total','joint_protein_total','joint_implied_residual_PDV',
             'separately_calibrated_residual_PDV','separately_calibrated_CPDV',
             'residual_PDV_difference','CPDV_difference')
weighted <- rbindlist(lapply(names(sets), function(name) {
  z <- disease[code %in% sets[[name]]]
  values <- lapply(metrics, function(metric) data.table(disease_set=name,
    n_diseases=nrow(z), metric=metric, estimate=weighted.mean(z[[metric]],z$n_incident),
    summary_type='Weighted mean of disease-level estimand'))
  # All diseases and weights are identical on both sides of this ratio.
  values[[length(values)+1L]] <- data.table(disease_set=name,n_diseases=nrow(z),
    metric='protein_total_over_remaining_total',
    estimate=weighted.mean(z$joint_protein_total,z$n_incident) /
      weighted.mean(1-z$joint_clinical_total,z$n_incident),
    summary_type='Ratio of matched weighted means')
  rbindlist(values)
}))
fwrite(weighted, file.path(output, 'weighted_summary.tsv'), sep='\t')
writeLines(c('Reused125 saved full-design bivariate REML fits; no model refits.',
 'Uses imputed primary covariates, including blood-cell PCs and targeted medication.',
 'Protein kernel is residualized for all those covariates.',
 'Recovered clinical fixed effects are GLS=OLS in the projected Gaussian model.',
 'Both observed components use marginal interval total-liability conversion.',
 'This is NOT an independently fitted joint latent-threshold model.',
 'Ratios are diagnostic comparisons, not an independent proof of the variance identity.',
 'No standard errors estimated. Unbounded estimates retained; flagged traits identified.'),
 file.path(output,'METHOD.txt'))
stopifnot(nrow(disease)==125L, !anyDuplicated(disease$code))
writeLines('Saved-fit extraction complete; interpretation is a working-model diagnostic.',
 file.path(output,'COMPLETE'))
print(weighted)
