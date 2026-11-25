cross_modality_default_engine <- function(components) {
  if (length(components)>1L && 'snp' %in% components) 'weighted_covariance_moments' else 'bivariate_REML'
}
