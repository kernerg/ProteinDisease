# ============================================================
# Generic cross-fitted REML / BLUP prediction engine
# ============================================================
#
# This file contains ONLY statistical prediction functions.  It has no UKB
# paths, ICD codes, protein names, or assumptions about how a protein matrix
# was constructed.
#
# INPUT CONTRACT
# --------------
# For one training/test split provide:
#   y_train        binary/continuous outcome used for REML/ridge fitting
#   X_train/test   protein feature matrix whose kernel is K = XX'/denominator
#   C_train/test   ordinary covariates (including intercept)
#   Z_train/test   optional additional UNPENALIZED predictors, e.g. PPC1..k
#
# The variance components are estimated on training data only.  The BLUP is
# exactly the ridge solution implied by the fitted REML noise:signal ratio.
# Optional Z columns are treated as fixed effects, not penalized.
#
# The baseline path intentionally preserves the mathematics of the historical
# GCTA_prediction/run_crossfit_protein_blup_0to10.R implementation.

make_folds <- function(eid, n_folds=5L, seed=20260817L) {
  set.seed(seed)
  ord <- sample(seq_along(eid), length(eid), replace=FALSE)
  fold <- integer(length(eid))
  fold[ord] <- rep(seq_len(n_folds), length.out=length(eid))
  fold
}

compute_partial_r2 <- function(y, score, C) {
  y <- as.numeric(y); score <- as.numeric(score); C <- as.matrix(C)
  ok <- is.finite(y) & is.finite(score) & complete.cases(C)
  y <- y[ok]; score <- score[ok]; C <- C[ok,,drop=FALSE]
  if (length(y) < 20L || length(unique(y)) < 2L) {
    return(list(r=NA_real_, r2=NA_real_, n=length(y),
                n_cases=sum(y==1), n_controls=sum(y==0)))
  }
  qrC <- qr(C)
  yr <- qr.resid(qrC, y)
  sr <- qr.resid(qrC, score)
  r <- if (sd(yr)>0 && sd(sr)>0) cor(yr,sr) else NA_real_
  list(r=r, r2=if (is.finite(r)) r^2 else NA_real_, n=length(y),
       n_cases=sum(y==1), n_controls=sum(y==0))
}

positive_feature_eigensystem <- function(X, qrC, denominator=ncol(X)) {
  X_res <- qr.resid(qrC, X)
  G <- crossprod(X_res); G <- (G+t(G))/2
  eig <- eigen(G, symmetric=TRUE)
  tol <- max(eig$values,0) * max(dim(X_res)) * .Machine$double.eps
  use <- is.finite(eig$values) & eig$values > tol
  if (!any(use)) stop("Protein matrix has zero residual rank.")
  d <- eig$values[use]
  V <- eig$vectors[,use,drop=FALSE]
  list(V=V, s=sqrt(d), lambda=d/denominator, rank=length(d),
       denominator=denominator, tolerance=tol)
}

# Historical univariate low-rank REML fit, preserved intentionally.
fit_univariate_spectral_reml <- function(y, X, C, denominator=ncol(X), maxit=500L) {
  y <- as.numeric(y); X <- as.matrix(X); C <- as.matrix(C)
  qrC <- qr(C)
  n_eff <- length(y)-qrC$rank
  if (n_eff <= 1L) stop("Non-positive residual degrees of freedom.")
  spec <- positive_feature_eigensystem(X, qrC, denominator)
  y_res <- as.numeric(qr.resid(qrC,y))
  XtY <- as.numeric(crossprod(X,y_res))
  Z <- as.numeric(crossprod(spec$V,XtY)/spec$s)
  yperp_ss <- sum(y_res^2)-sum(Z^2)
  tol_ss <- max(sum(y_res^2),1)*1e-10
  if (yperp_ss < -tol_ss) stop("Negative orthogonal residual sum of squares: ",yperp_ss)
  yperp_ss <- max(yperp_ss,0)
  n_perp <- n_eff-spec$rank
  if (n_perp < 0L) stop("n_perp < 0; inconsistent spectral rank.")

  nll <- function(par) {
    sg2 <- exp(par[1]); se2 <- exp(par[2])
    vv <- se2 + spec$lambda*sg2
    if (!is.finite(sg2)||!is.finite(se2)||any(!is.finite(vv))||any(vv<=0)) return(1e100)
    val <- 0.5*(n_perp*log(se2)+yperp_ss/se2+
                 sum(log(vv)+Z^2/vv)+n_eff*log(2*pi))
    if (is.finite(val)) val else 1e100
  }
  vy <- max(sum(y_res^2)/n_eff,1e-8)
  starts <- lapply(c(0.01,0.05,0.20,0.50), function(h)
    c(log(max(h*vy,1e-10)),log(max((1-h)*vy,1e-10))))
  fits <- lapply(starts,function(st) optim(st,nll,method="L-BFGS-B",
      lower=c(-23,-23),upper=c(3,3),control=list(maxit=maxit)))
  vals <- vapply(fits,function(z) z$value,numeric(1))
  if (!any(is.finite(vals)&vals<1e99)) stop("All univariate REML starts failed.")
  best <- which.min(vals); fit <- fits[[best]]
  sg2 <- exp(fit$par[1]); se2 <- exp(fit$par[2])

  # Exact feature BLUP for K = X X' / denominator.
  q <- sg2*Z/(se2+spec$lambda*sg2)
  beta <- as.numeric(spec$V %*% (spec$s*q) / spec$denominator)
  list(sigma_g2=sg2,sigma_e2=se2,h2_param=sg2/(sg2+se2), beta=beta,
       lambda_ridge=spec$denominator*se2/sg2,
       nll=fit$value,convergence=fit$convergence,message=fit$message,
       best_start=best,all_start_nll=vals,rank_C=qrC$rank,
       rank_X_res=spec$rank,n_eff=n_eff,n_perp=n_perp)
}

# Fit one training fold.  Additional Z columns are unpenalized fixed effects.
# Algebraically this is ridge regression after partialling both ordinary
# covariates and Z out of the protein features.  Fixed-effect coefficients are
# then recovered in the ordinary-covariate residual space.
fit_blup_fold <- function(y_train, X_train, C_train, Z_train=NULL,
                          denominator=ncol(X_train), maxit=500L) {
  y_train <- as.numeric(y_train)
  X_train <- as.matrix(X_train); C_train <- as.matrix(C_train)
  if (is.null(Z_train)) Z_train <- matrix(numeric(0), nrow=nrow(X_train), ncol=0L)
  Z_train <- as.matrix(Z_train)
  if (nrow(X_train)!=length(y_train)||nrow(C_train)!=length(y_train)||nrow(Z_train)!=length(y_train))
    stop("Training row-count mismatch.")

  C_aug <- if (ncol(Z_train)) cbind(C_train,Z_train) else C_train
  fit <- fit_univariate_spectral_reml(y_train,X_train,C_aug,denominator,maxit)

  alpha <- numeric(0)
  if (ncol(Z_train)) {
    # Recover the unpenalized Z coefficients after accounting for the BLUP.
    # Ordinary covariates remain nuisance terms and are not included in the
    # proteomic prediction score evaluated downstream.
    qrC <- qr(C_train)
    yr <- as.numeric(qr.resid(qrC,y_train))
    Xr <- qr.resid(qrC,X_train)
    Zr <- qr.resid(qrC,Z_train)
    resid_after_blup <- yr - as.numeric(Xr %*% fit$beta)
    alpha <- as.numeric(qr.coef(qr(Zr),resid_after_blup))
    alpha[!is.finite(alpha)] <- 0
  }
  fit$alpha_fixed <- alpha
  fit$n_extra_fixed <- ncol(Z_train)
  fit
}

predict_blup_fold <- function(fit, X_test, Z_test=NULL) {
  X_test <- as.matrix(X_test)
  p_protein <- as.numeric(X_test %*% fit$beta)
  if (is.null(Z_test)) Z_test <- matrix(numeric(0),nrow=nrow(X_test),ncol=0L)
  Z_test <- as.matrix(Z_test)
  p_fixed <- if (length(fit$alpha_fixed)) as.numeric(Z_test %*% fit$alpha_fixed) else rep(0,nrow(X_test))
  list(protein=p_protein, fixed_ppc=p_fixed, total=p_protein+p_fixed)
}

crossfit_blup <- function(y, X, C, fold, Z_fixed=NULL,
                          denominator=ncol(X), maxit=500L) {
  y <- as.numeric(y); X <- as.matrix(X); C <- as.matrix(C); fold <- as.integer(fold)
  if (is.null(Z_fixed)) Z_fixed <- matrix(numeric(0),nrow=nrow(X),ncol=0L)
  Z_fixed <- as.matrix(Z_fixed)
  N <- length(y); folds <- sort(unique(fold))
  pred_protein <- pred_fixed <- pred_total <- rep(NA_real_,N)
  metrics <- vector("list",length(folds)); coefs <- vector("list",length(folds))

  for (ii in seq_along(folds)) {
    f <- folds[ii]; te <- which(fold==f); tr <- which(fold!=f)
    if (!length(te)||!length(tr)) stop("Empty training/test fold.")
    fit <- fit_blup_fold(y[tr],X[tr,,drop=FALSE],C[tr,,drop=FALSE],Z_fixed[tr,,drop=FALSE],denominator,maxit)
    pp <- predict_blup_fold(fit,X[te,,drop=FALSE],Z_fixed[te,,drop=FALSE])
    pred_protein[te] <- pp$protein; pred_fixed[te] <- pp$fixed_ppc; pred_total[te] <- pp$total
    rr <- compute_partial_r2(y[te],pp$total,C[te,,drop=FALSE])
    metrics[[ii]] <- data.frame(
      heldout_fold=f,n_train=length(tr),n_cases_train=sum(y[tr]==1),n_test=length(te),n_cases_test=sum(y[te]==1),
      sigma_g2_train=fit$sigma_g2,sigma_e2_train=fit$sigma_e2,
      lambda_ridge_train=fit$lambda_ridge,h2_param_train=fit$h2_param,
      reml_nll=fit$nll,optim_convergence=fit$convergence,
      rank_C_train=fit$rank_C,rank_Xres_train=fit$rank_X_res,
      heldout_partial_r=rr$r,heldout_R2_obs=rr$r2)
    coefs[[ii]] <- list(beta=fit$beta,alpha=fit$alpha_fixed)
  }
  if (any(!is.finite(pred_total))) stop("At least one held-out prediction is non-finite.")
  list(pred_protein=pred_protein,pred_fixed_ppc=pred_fixed,pred_total=pred_total,
       fold_metrics=do.call(rbind,metrics),fold_coefficients=coefs,
       pooled=compute_partial_r2(y,pred_total,C))
}
