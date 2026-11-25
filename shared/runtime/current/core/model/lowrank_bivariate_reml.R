# Backward-compatible bivariate wrapper.
# The actual implementation now lives in lowrank_multivariate_reml.R so the
# same likelihood code is used for both C0/C10 and C0/C5/C10 models.
.wrapper_file <- tryCatch(normalizePath(sys.frame(1)$ofile), error=function(e) NA_character_)
if (!is.finite(nchar(.wrapper_file)) || is.na(.wrapper_file)) {
  stop("Cannot determine location of lowrank_bivariate_reml.R")
}
source(file.path(dirname(.wrapper_file), "lowrank_multivariate_reml.R"))

validate_bivariate_input <- function(x) {
  validate_multivariate_input(x, allowed_m=2L)
}

fit_bivariate_lowrank_reml <- function(input, maxit=4000L) {
  validate_bivariate_input(input)
  fit_multivariate_lowrank_reml(input, maxit=maxit)
}

contrast_variance <- function(fit, contrast=c(-1,1)) {
  z <- contrast_covariance(fit, contrast, contrast)
  list(
    Vp_kernel_scale=z$protein_kernel_scale,
    Ve=z$residual,
    fraction_kernel_scale=z$protein_kernel_scale/(z$protein_kernel_scale+z$residual)
  )
}

fixed_contrast_variance <- function(fit, contrast=c(-1,1)) {
  z <- fixed_contrast_covariance(fit, contrast, contrast)
  list(
    raw=z$raw,
    noise_correction=z$noise_correction,
    bias_corrected=z$bias_corrected,
    coefficients=z$coefficients1,
    vcov=fit$vcov_beta
  )
}
