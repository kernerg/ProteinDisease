.paper_full_cohort_N <- NULL
# ============================================================
# Liability-scale and temporal post-processing
# ============================================================
#
# The REML engine estimates observed-scale covariance matrices. This module
# converts chosen incident contrasts to the manuscript PDV estimand and, for
# the trivariate model, calculates early/late protein covariance and r_P.
#
# It intentionally does NOT fit the variance-component model.

.as_scale_table <- function(x) {
  if (is.null(x)) return(data.frame())
  if (is.data.frame(x)) return(as.data.frame(x))
  if (is.list(x) && !is.null(x$table)) return(as.data.frame(x$table))
  stop("liability_scales must be a data.frame or a list containing $table")
}

validate_liability_scales <- function(scales) {
  tab <- .as_scale_table(scales)
  need <- c("interval", "liability_model", "scale", "scale_valid")
  miss <- setdiff(need, names(tab))
  if (length(miss)) stop("Liability-scale table is missing: ", paste(miss, collapse=", "))
  if (!nrow(tab)) stop("Liability-scale table is empty")
  invisible(TRUE)
}

.safe_fraction <- function(vp, ve) {
  den <- vp + ve
  if (!is.finite(vp) || !is.finite(ve) || !is.finite(den) || den <= 0) return(NA_real_)
  vp / den
}

# Versioned normalization; preserve the fitted K, D and ascertainment factor.
# Age-invariant remains the conventional sensitivity transform.
liability_normalization_version <- "adjusted_observed_variance_v1"
liability_scale_with_normalization <- function(row) {
  sc <- as.numeric(row$scale[1])
  aware <- as.character(row$liability_model[1]) %in% c("age_linear", "all_fixed_effects")
  if (aware) {
    p <- as.numeric(row$sample_fraction[1])
    if (length(p)!=1L || !is.finite(p) || p<=0 || p>=1)
      stop("Covariate-aware normalization requires sample_fraction in (0,1)")
    attr(sc,"binary_variance") <- p*(1-p)
  }
  sc
}
liability_variance_from_components <- function(vp, ve, scale) {
  bv <- attr(scale,"binary_variance",exact=TRUE)
  if (!is.null(bv)) return(as.numeric(scale)*vp/bv)
  as.numeric(scale)*vp/(vp+ve)
}
liability_variance_gradient <- function(vp, ve, scale) {
  vp<-as.numeric(vp);ve<-as.numeric(ve)
  bv <- attr(scale,"binary_variance",exact=TRUE)
  if (!is.null(bv)) return(c(vp=as.numeric(scale)/bv,ve=0))
  c(vp=as.numeric(scale)*ve/(vp+ve)^2,ve=-as.numeric(scale)*vp/(vp+ve)^2)
}

# Observed-scale variance or covariance for one or two contrasts.
# For variance, leave contrast2=NULL. For covariance, provide both contrasts.
observed_contrast_components <- function(fit, metadata, contrast1, contrast2=NULL) {
  if (is.null(metadata$kernel_trace_remainder))
    stop("metadata$kernel_trace_remainder is required")
  if (is.null(contrast2)) contrast2 <- contrast1

  cv <- contrast_covariance(fit, contrast1, contrast2)
  fx <- fixed_contrast_covariance(fit, contrast1, contrast2)

  V_random <- cv$protein_kernel_scale * as.numeric(metadata$kernel_trace_remainder)
  V_residual <- cv$residual
  V_fixed_raw <- fx$raw
  V_fixed_noise <- fx$noise_correction
  V_fixed_corrected <- fx$bias_corrected

  list(
    V_P_kernel_scale=cv$protein_kernel_scale,
    kernel_trace_remainder=as.numeric(metadata$kernel_trace_remainder),
    V_random_observed=V_random,
    V_fixed_raw_observed=V_fixed_raw,
    V_fixed_noise_correction_observed=V_fixed_noise,
    V_fixed_bias_corrected_observed=V_fixed_corrected,
    V_protein_total_random_only_observed=V_random,
    V_protein_total_with_fixed_raw_observed=V_random + V_fixed_raw,
    V_protein_total_with_fixed_bias_corrected_observed=V_random + V_fixed_corrected,
    V_residual_observed=V_residual,
    PDV_observed_random_only=.safe_fraction(V_random, V_residual),
    PDV_observed_with_fixed_raw=.safe_fraction(V_random + V_fixed_raw, V_residual),
    PDV_observed_with_fixed_bias_corrected=.safe_fraction(V_random + V_fixed_corrected, V_residual)
  )
}

# Summarize one variance contrast on all requested liability scales for one
# follow-up interval.
summarize_liability_scale <- function(fit, metadata, liability_scales,
                                      contrast, interval,
                                      primary_liability_model=NULL) {
  validate_liability_scales(liability_scales)
  tab <- .as_scale_table(liability_scales)
  # Apply frozen full-cohort scale definitions only to matching full-cohort sizes.
  cohort_file <- file.path(Sys.getenv("PD_SOURCE_ROOT"), "intermediate/protein_space/03_paper_cohort/paper_cohort_fixed_effects.rds")
  if (length(metadata$code)==1L && grepl("^[A-Z][0-9]{2}$",metadata$code) && length(metadata$n)==1L && file.exists(cohort_file)) {
    if (is.null(.paper_full_cohort_N)) .paper_full_cohort_N <<- readRDS(cohort_file)$N
    Nfull <- .paper_full_cohort_N
    if (identical(as.integer(metadata$n),as.integer(Nfull))) {
      sf <- file.path(file.path(Sys.getenv("PD_SOURCE_ROOT"), "intermediate/liability_transforms/three_model_sensitivity"),metadata$code,"liability_scales.tsv")
      if (!file.exists(sf)) stop("Missing three-transform scales for full cohort: ",sf)
      tab <- as.data.frame(data.table::fread(sf))
    }
  }
  obs <- observed_contrast_components(fit, metadata, contrast)

  tab <- tab[as.character(tab$interval) == as.character(interval), , drop=FALSE]
  if (!nrow(tab)) stop("No liability-scale rows for interval: ", interval)

  keep_scale <- intersect(
    c("interval","liability_model","sample_fraction","K","D","scale","scale_valid"),
    names(tab)
  )
  out <- tab[, keep_scale, drop=FALSE]
  valid_scale <- as.logical(out$scale_valid) & is.finite(as.numeric(out$scale))
  scl <- as.numeric(out$scale)
  scl[!valid_scale] <- NA_real_

  out$scale_legacy <- scl
  out$normalization_version <- ifelse(out$liability_model %in% c("age_linear","all_fixed_effects"),
                                     liability_normalization_version,"conventional_binary_variance")
  calculate <- function(vp) vapply(seq_len(nrow(out)),function(i) {
    if (!valid_scale[i]) return(NA_real_)
    liability_variance_from_components(vp,obs$V_residual_observed,
                                      liability_scale_with_normalization(out[i,,drop=FALSE]))
  },numeric(1))
  out$PDV_liability_random_only <- calculate(obs$V_random_observed)
  out$PDV_liability_with_fixed_raw <- calculate(obs$V_random_observed+obs$V_fixed_raw_observed)
  out$PDV_liability_with_fixed_bias_corrected <- calculate(obs$V_random_observed+obs$V_fixed_bias_corrected_observed)

  use_fixed <- identical(as.character(metadata$mode), "fixed_addback")
  out$PDV_observed <- if (use_fixed) obs$PDV_observed_with_fixed_bias_corrected else obs$PDV_observed_random_only
  out$PDV_liability <- if (use_fixed) out$PDV_liability_with_fixed_bias_corrected else out$PDV_liability_random_only
  out$pi2 <- out$PDV_liability

  out$code <- as.character(metadata$code)
  out$k <- as.integer(metadata$k)
  out$mode <- as.character(metadata$mode)
  out$model_type <- as.character(metadata$model_type)
  out$fit_ok <- isTRUE(fit$fit_ok)
  out$convergence <- as.integer(fit$convergence)
  out$nll <- as.numeric(fit$nll)
  out$V_P_kernel_scale <- obs$V_P_kernel_scale
  out$kernel_trace_remainder <- obs$kernel_trace_remainder
  out$V_random_observed <- obs$V_random_observed
  out$V_fixed_raw_observed <- obs$V_fixed_raw_observed
  out$V_fixed_noise_correction_observed <- obs$V_fixed_noise_correction_observed
  out$V_fixed_bias_corrected_observed <- obs$V_fixed_bias_corrected_observed
  out$V_residual_observed <- obs$V_residual_observed
  out$PDV_observed_random_only <- obs$PDV_observed_random_only
  out$PDV_observed_with_fixed_raw <- obs$PDV_observed_with_fixed_raw
  out$PDV_observed_with_fixed_bias_corrected <- obs$PDV_observed_with_fixed_bias_corrected
  out$is_primary <- !is.null(primary_liability_model) &
    as.character(out$liability_model) == as.character(primary_liability_model)
  out
}

# Trivariate temporal summary for C0,C5,C10.
# Returns early (0-5), late (5-10), and cross-window protein covariance/r_P.
summarize_temporal_trivariate <- function(fit, metadata, liability_scales,
                                          early_interval="0-5 years",
                                          late_interval="5-10 years",
                                          primary_liability_model="age_linear") {
  if (fit$n_traits != 3L) stop("Temporal summary requires a trivariate fit")
  early <- c(-1, 1, 0)
  late  <- c( 0,-1, 1)

  early_tab <- summarize_liability_scale(
    fit, metadata, liability_scales, early, early_interval, primary_liability_model
  )
  late_tab <- summarize_liability_scale(
    fit, metadata, liability_scales, late, late_interval, primary_liability_model
  )

  # Cross-window covariance. For fixed_addback, use the same bias-corrected
  # fixed-effect convention as for the marginal early/late variances.
  cross <- observed_contrast_components(fit, metadata, early, late)
  eobs <- observed_contrast_components(fit, metadata, early)
  lobs <- observed_contrast_components(fit, metadata, late)
  use_fixed <- identical(as.character(metadata$mode), "fixed_addback")

  cov_p <- if (use_fixed) cross$V_protein_total_with_fixed_bias_corrected_observed else cross$V_random_observed
  var_e <- if (use_fixed) eobs$V_protein_total_with_fixed_bias_corrected_observed else eobs$V_random_observed
  var_l <- if (use_fixed) lobs$V_protein_total_with_fixed_bias_corrected_observed else lobs$V_random_observed
  r_p <- if (is.finite(var_e) && is.finite(var_l) && var_e > 0 && var_l > 0) cov_p/sqrt(var_e*var_l) else NA_real_

  temporal <- data.frame(
    code=metadata$code,
    k=metadata$k,
    mode=metadata$mode,
    model_type=metadata$model_type,
    early_interval=early_interval,
    late_interval=late_interval,
    protein_covariance_early_late_observed=cov_p,
    protein_variance_early_observed=var_e,
    protein_variance_late_observed=var_l,
    r_P_early_late=r_p,
    residual_covariance_early_late_observed=cross$V_residual_observed,
    fit_ok=isTRUE(fit$fit_ok),
    convergence=fit$convergence,
    nll=fit$nll
  )

  list(early=early_tab, late=late_tab, temporal=temporal)
}
