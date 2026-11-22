# ============================================================
# Public temporal correlation adapter for trivariate unbounded low-rank REML
# ============================================================
# The canonical trivariate estimator fits (D0_5,D5_10,C0).  This adapter exposes
# the validated one-step Fisher estimator of the normalized early/late random-
# component covariance without constraining the point estimate to [-1,1].
#
# The numerical implementation was validated previously under a historical
# internal name. The active primary analysis now uses the explicitly
# named trivariate-unbounded backend and public function below.

estimate_unbounded_cross_interval_component_correlation_onestep <- function(
    input_interval, direct_interval_psd_fit, preferred_method="Fisher") {
  if (!exists("trivariate_unbounded_temporal_onestep_r",mode="function",inherits=TRUE))
    stop("Load the validated temporal one-step backend before this adapter")
  ans <- trivariate_unbounded_temporal_onestep_r(
    input=input_interval,
    base_fit=direct_interval_psd_fit,
    preferred_method=preferred_method
  )
  ans$public_estimator_name <- "unbounded_cross_interval_component_correlation_onestep"
  ans$basis <- "D0_5=C5-C0,D5_10=C10-C5,C0"
  ans
}

summarize_unbounded_cross_interval_component_correlation_onestep <- function(x) {
  z <- trivariate_unbounded_temporal_onestep_summary(x)
  z$estimator <- "unbounded_cross_interval_component_correlation_onestep"
  z$basis <- "D0_5=C5-C0,D5_10=C10-C5,C0"
  z
}
