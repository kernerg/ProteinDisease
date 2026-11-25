# ============================================================
# Empirical-Bayes spectral decomposition of a fitted FULL-K model
# ============================================================
#
# This is an exploratory post-processing diagnostic.  It DOES NOT refit REML.
# It conditions on the covariance matrices estimated by the ordinary full-K
# multivariate REML and asks how the realized disease signal is distributed
# across the natural PPC feature directions.
#
# Full model in the participant spectral basis:
#
#   z_l = gamma_l + e_l
#   gamma_l ~ N(0, lambda_l Sigma_P)
#   e_l     ~ N(0,          Sigma_E)
#
# independently across kernel eigen-directions l.  For a disease contrast c,
# the posterior second moment of the protein score along spectral direction l
# is
#
#   E[(c' gamma_l)^2 | y] = mu_l^2 + v_l.
#
# The total posterior expected score variance is therefore
#
#   sum_l (mu_l^2 + v_l) / n_eff.
#
# To allocate this quantity back to the frozen natural PPC feature columns,
# use F = U A, with A A' = diag(lambda).  If theta is the natural-feature
# coefficient vector for contrast c, then gamma = A theta and
#
#   Var(F theta) = theta' (A'A) theta / n_eff.
#
# The Euler allocation
#
#   C_j = E[ theta_j (A'A theta)_j | y ] / n_eff
#
# sums EXACTLY to the posterior expected total even when covariate projection
# makes the frozen natural PPC columns only quasi-orthogonal.  C_j can in
# principle be negative when cross-axis covariance is important; that is a
# feature of an exact additive allocation of a quadratic form, not a failure.
#
# This diagnostic should not be called a new REML variance component.  It is a
# plug-in empirical-Bayes posterior decomposition conditional on the fitted
# full-K Sigma_P and Sigma_E.

symm_eb <- function(x) (x + t(x)) / 2

posterior_fullK_spectral_contrast <- function(input, fit, Aall, contrast,
                                               numerical_tol=1e-10) {
  Z <- as.matrix(input$Z)
  lambda <- as.numeric(input$lambda)
  Aall <- as.matrix(Aall)
  cvec <- as.numeric(contrast)
  Sigma_P <- symm_eb(as.matrix(fit$Sigma_P))
  Sigma_E <- symm_eb(as.matrix(fit$Sigma_E))

  if (nrow(Z) != length(lambda)) stop("Z/lambda dimension mismatch")
  if (nrow(Aall) != length(lambda)) stop("Aall/lambda dimension mismatch")
  if (length(cvec) != ncol(Z)) stop("Contrast length does not match trait count")
  if (!all(dim(Sigma_P) == c(ncol(Z), ncol(Z)))) stop("Sigma_P dimension mismatch")
  if (!all(dim(Sigma_E) == c(ncol(Z), ncol(Z)))) stop("Sigma_E dimension mismatch")
  if (ncol(input$A_removed) != 0L || ncol(input$Q_fixed) != 0L)
    stop("Empirical-Bayes spectral diagnostic requires the unmodified full-K input")
  if (!isTRUE(fit$fit_ok)) stop("Full-K REML fit is not valid")
  if (any(!is.finite(lambda)) || any(lambda <= 0)) stop("Invalid kernel eigenvalues")

  # Geometry contract from input_build/04_build_analysis_spectral_geometry.R.
  row_norm <- rowSums(Aall^2)
  geom_err <- max(abs(row_norm-lambda)) / max(1,max(lambda))
  if (!is.finite(geom_err) || geom_err > 1e-7)
    stop("Aall does not satisfy diag(Aall Aall') = lambda")

  r <- length(lambda)
  m <- ncol(Z)
  mu <- numeric(r)
  vv <- numeric(r)

  for (l in seq_len(r)) {
    G <- lambda[l] * Sigma_P
    V <- symm_eb(G + Sigma_E)
    RV <- tryCatch(chol(V), error=function(e) NULL)
    if (is.null(RV)) stop("Non-positive spectral phenotype covariance at direction ", l)
    Vinv_z <- backsolve(RV, forwardsolve(t(RV), Z[l,]))
    post_mean <- as.numeric(G %*% Vinv_z)

    # G - G V^{-1} G, computed with Cholesky solves and symmetrized.
    Vinv_G <- backsolve(RV, forwardsolve(t(RV), G))
    post_cov <- symm_eb(G - G %*% Vinv_G)
    ev <- eigen(post_cov, symmetric=TRUE, only.values=TRUE)$values
    if (min(ev) < -1e-7 * max(1,max(abs(ev))))
      stop("Posterior covariance is materially non-PSD at spectral direction ", l)

    mu[l] <- sum(cvec * post_mean)
    vv[l] <- as.numeric(t(cvec) %*% post_cov %*% cvec)
    if (vv[l] < 0 && vv[l] > -numerical_tol) vv[l] <- 0
    if (!is.finite(vv[l]) || vv[l] < 0) stop("Invalid posterior contrast variance")
  }

  n_eff <- as.numeric(input$metadata$n_eff)
  if (!is.finite(n_eff) || n_eff <= 0) n_eff <- as.numeric(fit$n_eff)
  if (!is.finite(n_eff) || n_eff <= 0) stop("Invalid n_eff")

  # Exact total in the orthonormal participant spectral basis.
  total_mean <- sum(mu^2) / n_eff
  total_uncertainty <- sum(vv) / n_eff
  total_second <- total_mean + total_uncertainty

  # Map the posterior mean back to frozen natural-PPC feature coefficients.
  # A A' = D_lambda, so A^+ = A' D_lambda^{-1}.
  theta_mean <- as.numeric(crossprod(Aall, mu/lambda))
  Gtheta_mean <- as.numeric(crossprod(Aall, mu))

  # Exact Euler allocation of posterior quadratic-form expectation.
  mean_alloc <- theta_mean * Gtheta_mean / n_eff
  uncertainty_alloc <- colSums(sweep(Aall^2, 1L, vv/lambda, "*")) / n_eff
  contribution <- mean_alloc + uncertainty_alloc

  allocation_error <- sum(contribution) - total_second
  if (abs(allocation_error) > 1e-8 * max(1,abs(total_second)))
    stop("Natural-PPC allocation does not reconstruct posterior total; error=", allocation_error)

  # Optional self-only quantity.  This is the familiar lambda_j E(theta_j^2)
  # expression when the natural PPC columns are orthogonal.  After covariate
  # projection they are only quasi-orthogonal, so this does NOT sum exactly;
  # it is saved only as a diagnostic next to the exact Euler allocation.
  sP <- as.numeric(t(cvec) %*% Sigma_P %*% cvec)
  rowspace_diag <- colSums(sweep(Aall^2, 1L, 1/lambda, "*"))
  theta_var <- sP * pmax(0, 1-rowspace_diag) +
    colSums(sweep(Aall^2, 1L, vv/(lambda^2), "*"))
  feature_diag <- colSums(Aall^2) / n_eff
  self_second <- feature_diag * (theta_mean^2 + theta_var)

  list(
    mu_spectral=mu,
    var_spectral=vv,
    theta_mean=theta_mean,
    theta_var=theta_var,
    feature_trace_fraction=feature_diag,
    mean_contribution_observed=mean_alloc,
    uncertainty_contribution_observed=uncertainty_alloc,
    contribution_observed=contribution,
    self_second_moment_observed=self_second,
    total_mean_score_variance_observed=total_mean,
    total_posterior_uncertainty_observed=total_uncertainty,
    total_second_moment_observed=total_second,
    classic_kernel_scale_observed=sP,
    classic_random_variance_observed=sP * sum(lambda)/n_eff,
    allocation_error=allocation_error,
    geometry_row_norm_relative_error=geom_err
  )
}
