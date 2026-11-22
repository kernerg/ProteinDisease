# ============================================================
# Cross-fitted bivariate C0/C10 REML -> protein BLUP prediction
# ============================================================
#
# This file adds the prediction machinery needed to make the manuscript's
# primary prediction analysis use the same bivariate cumulative-disease model
# as the primary PDV analysis.
#
# For training participants we fit
#
#   Cov([C0,C10]) = K_P \otimes Sigma_P + I \otimes Sigma_E,
#   K_P = X_r X_r' / denominator,
#
# where X_r is the ordinary-fixed-effect residualized protein matrix and the
# primary pipeline passes denominator = P * frozen full-paper raw_trace_mean,
# exactly matching the unit-trace scaling of the primary PDV kernel.
#
# after projecting both cumulative traits and X on the ordinary fixed effects.
# The held-out protein score is the BLUP of the incident contrast
#
#   Y_0to10 = C10 - C0.
#
# If X_r = U diag(s) V', lambda_j = s_j^2/denominator and z_j = U_j'Y_r, then
#
#   E[g_j | z_j] = lambda_j Sigma_P
#                    (Sigma_E + lambda_j Sigma_P)^(-1) z_j,
#
# and the corresponding feature coefficients are obtained by dividing the
# spectral random-effect coordinate by s_j and rotating back with V.
#
# Required functions supplied by sourced files:
#   * compute_partial_r2()               [prediction_engine.R]
#   * fit_multivariate_lowrank_reml()    [model/lowrank_multivariate_reml.R]
#   * symm()                             [model/lowrank_multivariate_reml.R]

.biv_positive_feature_spectrum <- function(X, qrC, denominator=ncol(X)) {
  X <- as.matrix(X)
  Xr <- qr.resid(qrC, X)
  G <- crossprod(Xr)
  G <- (G + t(G)) / 2
  ee <- eigen(G, symmetric=TRUE)
  tol <- max(ee$values, 0) * max(dim(Xr)) * .Machine$double.eps
  use <- is.finite(ee$values) & ee$values > tol
  if (!any(use)) stop("Protein matrix has zero residual rank in training fold")
  d <- ee$values[use]
  V <- ee$vectors[, use, drop=FALSE]
  s <- sqrt(d)
  list(
    Xr=Xr,
    V=V,
    s=s,
    lambda=d/denominator,
    rank=length(d),
    denominator=denominator,
    tolerance=tol
  )
}

fit_bivariate_blup_fold <- function(Y_train, X_train, C_train,
                                    denominator=ncol(X_train), maxit=500L) {
  Y_train <- as.matrix(Y_train)
  X_train <- as.matrix(X_train)
  C_train <- as.matrix(C_train)
  if (ncol(Y_train) != 2L) stop("Bivariate prediction requires exactly C0 and C10")
  if (nrow(Y_train) != nrow(X_train) || nrow(Y_train) != nrow(C_train))
    stop("Training row-count mismatch")
  if (is.null(colnames(Y_train))) colnames(Y_train) <- c("C0","C10")

  qrC <- qr(C_train)
  n_eff <- nrow(Y_train) - qrC$rank
  if (n_eff <= 2L) stop("Non-positive residual degrees of freedom")

  spec <- .biv_positive_feature_spectrum(X_train, qrC, denominator)
  Yr <- qr.resid(qrC, Y_train)

  # U'Y without explicitly materializing the N x r matrix U:
  # U = Xr V diag(1/s).
  XtY <- crossprod(spec$Xr, Yr)
  Z <- sweep(crossprod(spec$V, XtY), 1L, spec$s, "/")
  colnames(Z) <- colnames(Y_train)

  Yperp <- crossprod(Yr) - crossprod(Z)
  Yperp <- (Yperp + t(Yperp)) / 2
  tol_ss <- max(sum(Yr^2), 1) * 1e-9
  if (min(eigen(Yperp, symmetric=TRUE, only.values=TRUE)$values) < -tol_ss)
    stop("Bivariate training Yperp is materially non-positive")
  # Numerical cleanup only; likelihood accepts a semidefinite cross-product.
  n_perp <- n_eff - spec$rank
  if (n_perp < 0L) stop("n_perp < 0; inconsistent training spectral rank")

  input <- list(
    Z=Z,
    Yperp=Yperp,
    lambda=spec$lambda,
    n_perp=as.integer(n_perp),
    A_removed=matrix(numeric(0), nrow=spec$rank, ncol=0L),
    Q_fixed=matrix(numeric(0), nrow=spec$rank, ncol=0L),
    metadata=list(model_type="bivariate_prediction_training")
  )

  fit <- fit_multivariate_lowrank_reml(input, maxit=maxit)
  if (!isTRUE(fit$fit_ok))
    stop("Bivariate training REML did not converge cleanly")

  # Posterior mean feature coefficients for both cumulative traits.
  r <- spec$rank
  m <- 2L
  coef_spectral <- matrix(0, r, m)
  for (j in seq_len(r)) {
    Vj <- fit$Sigma_E + spec$lambda[j] * fit$Sigma_P
    rhs <- as.numeric(Z[j,])
    solved <- tryCatch(solve(Vj, rhs), error=function(e) NULL)
    if (is.null(solved) || any(!is.finite(solved)))
      stop("Failed to solve one bivariate BLUP spectral block")
    ghat <- as.numeric(spec$lambda[j] * fit$Sigma_P %*% solved)
    coef_spectral[j,] <- ghat / spec$s[j]
  }
  beta_traits <- spec$V %*% coef_spectral
  colnames(beta_traits) <- colnames(Y_train)
  beta_incident <- as.numeric(beta_traits %*% c(-1,1))

  c_inc <- c(-1,1)
  vp_inc_kernel <- as.numeric(t(c_inc) %*% fit$Sigma_P %*% c_inc)
  ve_inc <- as.numeric(t(c_inc) %*% fit$Sigma_E %*% c_inc)

  list(
    fit=fit,
    beta_traits=beta_traits,
    beta_incident=beta_incident,
    sigmaP_incident_kernel_scale=vp_inc_kernel,
    sigmaE_incident=ve_inc,
    lambda=spec$lambda,
    rank_C=qrC$rank,
    rank_X_res=spec$rank,
    n_eff=n_eff,
    n_perp=n_perp,
    denominator=denominator
  )
}

predict_bivariate_blup_fold <- function(fit, X_test) {
  X_test <- as.matrix(X_test)
  trait_scores <- X_test %*% fit$beta_traits
  colnames(trait_scores) <- colnames(fit$beta_traits)
  incident <- as.numeric(X_test %*% fit$beta_incident)
  list(traits=trait_scores, incident=incident)
}

crossfit_bivariate_blup <- function(Y, X, C, fold,
                                    denominator=ncol(X), maxit=500L) {
  Y <- as.matrix(Y)
  X <- as.matrix(X)
  C <- as.matrix(C)
  fold <- as.integer(fold)
  if (ncol(Y) != 2L) stop("Y must contain C0 and C10")
  if (is.null(colnames(Y))) colnames(Y) <- c("C0","C10")
  if (!all(c("C0","C10") %in% colnames(Y)))
    stop("Bivariate Y columns must be named C0 and C10")
  if (nrow(Y) != nrow(X) || nrow(Y) != nrow(C) || nrow(Y) != length(fold))
    stop("Cross-fit row-count mismatch")

  y_incident <- as.numeric(Y[,"C10"] - Y[,"C0"])
  if (any(!y_incident %in% c(0,1)))
    stop("C10-C0 is not a binary incident contrast")

  folds <- sort(unique(fold))
  pred_traits <- matrix(NA_real_, nrow(Y), 2L, dimnames=list(NULL,colnames(Y)))
  pred_incident <- rep(NA_real_, nrow(Y))
  metrics <- vector("list", length(folds))
  coefs <- vector("list", length(folds))

  for (ii in seq_along(folds)) {
    f <- folds[ii]
    te <- which(fold == f)
    tr <- which(fold != f)
    if (!length(te) || !length(tr)) stop("Empty training/test fold")

    ff <- fit_bivariate_blup_fold(
      Y[tr,,drop=FALSE], X[tr,,drop=FALSE], C[tr,,drop=FALSE],
      denominator=denominator, maxit=maxit
    )
    pp <- predict_bivariate_blup_fold(ff, X[te,,drop=FALSE])
    pred_traits[te,] <- pp$traits
    pred_incident[te] <- pp$incident

    rr <- compute_partial_r2(y_incident[te], pp$incident, C[te,,drop=FALSE])
    SP <- ff$fit$Sigma_P
    SE <- ff$fit$Sigma_E
    metrics[[ii]] <- data.frame(
      heldout_fold=f,
      n_train=length(tr),
      n_incident_train=sum(y_incident[tr]==1),
      n_prevalent_train=sum(Y[tr,"C0"]==1),
      n_test=length(te),
      n_incident_test=sum(y_incident[te]==1),
      n_prevalent_test=sum(Y[te,"C0"]==1),
      SigmaP_C0_C0=SP[1,1],
      SigmaP_C0_C10=SP[1,2],
      SigmaP_C10_C10=SP[2,2],
      SigmaE_C0_C0=SE[1,1],
      SigmaE_C0_C10=SE[1,2],
      SigmaE_C10_C10=SE[2,2],
      SigmaP_incident_kernel_scale=ff$sigmaP_incident_kernel_scale,
      SigmaE_incident=ff$sigmaE_incident,
      reml_nll=ff$fit$nll,
      optim_convergence=ff$fit$convergence,
      rank_C_train=ff$rank_C,
      rank_Xres_train=ff$rank_X_res,
      heldout_partial_r=rr$r,
      heldout_R2_obs=rr$r2,
      stringsAsFactors=FALSE
    )
    coefs[[ii]] <- list(
      beta_C0=ff$beta_traits[,"C0"],
      beta_C10=ff$beta_traits[,"C10"],
      beta_incident=ff$beta_incident
    )
  }

  if (any(!is.finite(pred_incident)) || any(!is.finite(pred_traits)))
    stop("At least one held-out bivariate BLUP prediction is non-finite")

  list(
    pred_traits=pred_traits,
    pred_incident=pred_incident,
    fold_metrics=do.call(rbind,metrics),
    fold_coefficients=coefs,
    pooled=compute_partial_r2(y_incident, pred_incident, C),
    y_incident=y_incident
  )
}
