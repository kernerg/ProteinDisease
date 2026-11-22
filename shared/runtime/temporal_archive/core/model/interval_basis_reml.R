# ============================================================
# DEPRECATED COMPATIBILITY WRAPPER
# ============================================================
# Historical name: interval_basis_reml.R / "Model D".
# Canonical implementation: model/unbounded_lowrank_reml.R
#
# New code should source unbounded_lowrank_reml.R and use the explicit
# bivariate/trivariate unbounded low-rank REML names.  These aliases are kept so
# completed analyses, historical tests and old launchers remain reproducible.

.this_file <- sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
.wrapper_dir <- tryCatch(dirname(normalizePath(.this_file)), error=function(e) getwd())
if (!file.exists(file.path(.wrapper_dir,"unbounded_lowrank_reml.R"))) {
  # When sourced rather than run directly, commandArgs() points to the caller.
  .wrapper_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error=function(e) .wrapper_dir)
}
source(file.path(.wrapper_dir,"unbounded_lowrank_reml.R"), local=FALSE)

.model_d_require_base <- .unbounded_reml_require_base
model_d_or <- unbounded_reml_or
model_d_symm <- unbounded_reml_symm
model_d_sym_pairs <- unbounded_reml_sym_pairs
model_d_pack_raw_sym <- unbounded_reml_pack_raw_sym
model_d_unpack_raw_sym <- unbounded_reml_unpack_raw_sym
model_d_pack_cov_exact <- unbounded_reml_pack_cov_exact
model_d_pd_floor <- unbounded_reml_pd_floor
model_d_bivariate_basis <- unbounded_reml_bivariate_basis
model_d_trivariate_basis <- unbounded_reml_trivariate_basis
model_d_transform_covariance <- unbounded_reml_transform_covariance
model_d_inverse_transform_covariance <- unbounded_reml_inverse_transform_covariance
model_d_transform_input <- unbounded_reml_transform_input
model_d_transform_fit <- unbounded_reml_transform_fit
model_d_inverse_transform_fit <- unbounded_reml_inverse_transform_fit
model_d_make_diagonal_seed <- unbounded_reml_make_diagonal_seed
model_d_validate_fullK_input <- unbounded_reml_validate_fullK_input
model_d_fullK_nll_from_covariances <- unbounded_reml_fullK_nll_from_covariances
model_d_make_zero_reference <- unbounded_reml_make_zero_reference
fit_model_d_fullK <- fit_unbounded_reml_fullK
fit_model_d_direct_psd <- fit_unbounded_reml_direct_psd
model_d_basis_invariance_check <- unbounded_reml_basis_invariance_check
model_d_fitted_basis_roundtrip_check <- unbounded_reml_fitted_basis_roundtrip_check
