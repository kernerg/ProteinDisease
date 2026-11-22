# ============================================================
# Kernel-trace bookkeeping for PPC removal / fixed add-back
# ============================================================
#
# This module contains no UK Biobank I/O.  It converts the generic spectral
# representation into the mean random-kernel trace used when reporting
# observed-scale variance components.
#
# For removed_only:
#   K_random = K_full - A_removed A_removed'
#
# For fixed_addback:
#   the fixed span Q is projected out by REML.  The retained random trace is
#   therefore tr[(I-QQ') K_full (I-QQ')] / n_eff.  This is the convention used
#   by the validated PPC_basis_exact_v5 fixed-PPC implementation.

kernel_trace_components <- function(lambda, A_removed, Q_fixed, n_eff, mode) {
  lambda <- as.numeric(lambda)
  A_removed <- as.matrix(A_removed)
  Q_fixed <- as.matrix(Q_fixed)
  n_eff <- as.numeric(n_eff)

  if (!length(lambda) || any(!is.finite(lambda)) || any(lambda <= 0))
    stop("lambda must contain positive finite values")
  if (length(n_eff) != 1L || !is.finite(n_eff) || n_eff <= 0)
    stop("n_eff must be one positive finite value")
  if (nrow(A_removed) != length(lambda) || nrow(Q_fixed) != length(lambda))
    stop("A_removed/Q_fixed row counts must match length(lambda)")
  if (!mode %in% c("full", "removed_only", "fixed_addback"))
    stop("Unknown mode: ", mode)

  full <- sum(lambda) / n_eff
  removed_feature <- if (ncol(A_removed)) sum(A_removed^2) / n_eff else 0
  removed_fixed <- if (ncol(Q_fixed)) {
    sum(Q_fixed * sweep(Q_fixed, 1L, lambda, "*")) / n_eff
  } else 0

  remainder <- switch(
    mode,
    full = full,
    removed_only = full - removed_feature,
    fixed_addback = full - removed_fixed
  )

  if (!is.finite(remainder) || remainder < -1e-10)
    stop("Invalid retained random-kernel trace")

  list(
    full=full,
    removed_feature_exact=removed_feature,
    removed_fixed_projection=removed_fixed,
    remainder=max(remainder, 0),
    definition=switch(
      mode,
      full="Full protein kernel trace",
      removed_only="Trace of exact natural-feature remainder kernel",
      fixed_addback="Trace of full protein kernel after projection off fixed PPC span (validated v5 convention)"
    )
  )
}
