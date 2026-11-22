# ============================================================
# Canonical feature-level BLUP for the bivariate unbounded low-rank REML model
# ============================================================
#
# Scientific estimand:
#   cumulative input traits: (C0, C10)
#   fitted interval basis:   (D0_10 = C10-C0, C0)
#
# This file does NOT define another REML likelihood.  It constructs the standard
# low-rank input from a feature matrix, calls fit_bivariate_unbounded_lowrank_reml()
# from model/unbounded_lowrank_reml.R, and converts the fitted component into
# feature coefficients / BLUP scores.  Prediction and localization share this
# exact adapter.
#
# Source before this file:
#   model/lowrank_multivariate_reml.R
#   model/unbounded_lowrank_reml.R

.bu_blup_symm <- function(x) (as.matrix(x) + t(as.matrix(x))) / 2

.bu_blup_require <- function() {
  need <- c("fit_bivariate_unbounded_lowrank_reml", "validate_multivariate_input")
  miss <- need[!vapply(need, exists, logical(1), mode="function", inherits=TRUE)]
  if (length(miss)) stop("bivariate_unbounded_lowrank_reml_feature_blup.R missing required functions: ", paste(miss, collapse=", "))
  invisible(TRUE)
}

bivariate_unbounded_feature_spectrum <- function(X, qrC, denominator=ncol(X)) {
  X <- as.matrix(X)
  if (!is.finite(denominator) || denominator <= 0) stop("Feature-kernel denominator must be positive")
  Xr <- qr.resid(qrC, X)
  G <- .bu_blup_symm(crossprod(Xr))
  ee <- eigen(G, symmetric=TRUE)
  tol <- max(ee$values, 0) * max(dim(Xr)) * .Machine$double.eps
  use <- is.finite(ee$values) & ee$values > max(tol, 1e-12)
  if (!any(use)) stop("Feature matrix has zero residual rank")
  d <- ee$values[use]
  V <- ee$vectors[,use,drop=FALSE]
  s <- sqrt(d)
  list(Xr=Xr, V=V, s=s, lambda=d/denominator, rank=length(d), denominator=denominator, tolerance=tol)
}

build_bivariate_unbounded_fullK_input <- function(Y_C0_C10, X, C, denominator=ncol(X), metadata=list()) {
  .bu_blup_require()
  Y <- as.matrix(Y_C0_C10); X <- as.matrix(X); C <- as.matrix(C)
  if (nrow(Y)!=nrow(X) || nrow(Y)!=nrow(C)) stop("Y/X/C row-count mismatch")
  if (ncol(Y)!=2L) stop("Bivariate feature adapter requires exactly two traits")
  if (is.null(colnames(Y))) colnames(Y) <- c("C0","C10")
  if (!identical(colnames(Y), c("C0","C10"))) {
    jj <- match(c("C0","C10"), colnames(Y))
    if (anyNA(jj)) stop("Y must contain C0 and C10")
    Y <- Y[,jj,drop=FALSE]
  }
  qrC <- qr(C)
  if (qrC$rank != ncol(C)) stop("Fixed-effect design is rank deficient")
  n_eff <- nrow(Y) - qrC$rank
  if (n_eff <= 2L) stop("Non-positive residual degrees of freedom")
  spec <- bivariate_unbounded_feature_spectrum(X, qrC, denominator)
  Yr <- qr.resid(qrC, Y)
  XtY <- crossprod(spec$Xr, Yr)
  Z <- sweep(crossprod(spec$V, XtY), 1L, spec$s, "/")
  colnames(Z) <- c("C0","C10")
  Yperp <- .bu_blup_symm(crossprod(Yr) - crossprod(Z))
  n_perp <- n_eff - spec$rank
  if (n_perp < 0L) stop("n_perp < 0; inconsistent feature spectral rank")
  md <- c(list(
    model_type="bivariate",
    traits=c("C0","C10"),
    contrasts=list(incident_0to10=c(-1,1)),
    n=nrow(Y),
    n_eff=n_eff,
    kernel_trace_remainder=sum(spec$lambda)/n_eff,
    feature_kernel_denominator=denominator,
    feature_rank=spec$rank
  ), metadata)
  input <- list(
    Z=Z,
    Yperp=Yperp,
    lambda=as.numeric(spec$lambda),
    n_perp=as.integer(n_perp),
    A_removed=matrix(numeric(0),nrow=spec$rank,ncol=0L),
    Q_fixed=matrix(numeric(0),nrow=spec$rank,ncol=0L),
    metadata=md
  )
  validate_multivariate_input(input)
  list(input=input, spectrum=spec, qrC=qrC, Y_residual=Yr)
}

fit_bivariate_unbounded_feature_blup <- function(Y_C0_C10, X, C,
                                                 denominator=ncol(X),
                                                 maxit=4000L,
                                                 metadata=list()) {
  built <- build_bivariate_unbounded_fullK_input(
    Y_C0_C10=Y_C0_C10, X=X, C=C, denominator=denominator, metadata=metadata
  )
  canonical <- fit_bivariate_unbounded_lowrank_reml(
    input=built$input,
    reference_fit=NULL,
    maxit=maxit
  )
  if (!isTRUE(canonical$fit$fit_ok)) stop("Bivariate unbounded low-rank REML did not converge cleanly")

  spec <- built$spectrum
  fitD <- canonical$fit
  ZD <- as.matrix(canonical$input_interval$Z)
  Sp <- as.matrix(fitD$Sigma_P)
  Se <- as.matrix(fitD$Sigma_E)
  if (!identical(colnames(ZD), c("D0_10","C0"))) stop("Unexpected interval-basis trait order")

  Q <- matrix(0, nrow=spec$rank, ncol=2L)
  for (j in seq_len(spec$rank)) {
    A <- Se + spec$lambda[j]*Sp
    sol <- tryCatch(solve(A, ZD[j,]), error=function(e) NULL)
    if (is.null(sol) || any(!is.finite(sol))) stop("Failed to solve one bivariate unbounded BLUP spectral block")
    Q[j,] <- as.numeric(Sp %*% sol)
  }
  beta_interval <- spec$V %*% sweep(Q,1L,spec$s,"*") / spec$denominator
  colnames(beta_interval) <- c("D0_10","C0")

  # New = Old %*% T, so Old coefficients = New coefficients %*% solve(T).
  beta_cumulative <- beta_interval %*% solve(canonical$basis$T)
  colnames(beta_cumulative) <- c("C0","C10")
  beta_incident <- as.numeric(beta_interval[,"D0_10"])

  list(
    canonical_fit=canonical,
    fit=fitD,
    input_cumulative=built$input,
    input_interval=canonical$input_interval,
    beta_interval=beta_interval,
    beta_cumulative=beta_cumulative,
    beta_incident=beta_incident,
    spectrum=spec,
    qrC=built$qrC,
    n_eff=nrow(Y_C0_C10)-built$qrC$rank,
    n_perp=built$input$n_perp,
    denominator=spec$denominator,
    component_variance_incident_coefficient=as.numeric(Sp[1,1]),
    residual_variance_incident=as.numeric(Se[1,1]),
    min_total_factor=fitD$min_total_factor,
    estimator="bivariate_unbounded_lowrank_REML_C0_C10minusC0"
  )
}

predict_bivariate_unbounded_feature_blup <- function(fit, X_new) {
  X_new <- as.matrix(X_new)
  list(
    cumulative=X_new %*% fit$beta_cumulative,
    interval=X_new %*% fit$beta_interval,
    incident=as.numeric(X_new %*% fit$beta_incident)
  )
}

build_bivariate_unbounded_fullK_input_from_spectrum <- function(Y_C0_C10, X, C, spectrum, metadata=list()) {
  .bu_blup_require()
  Y<-as.matrix(Y_C0_C10);X<-as.matrix(X);C<-as.matrix(C);spec<-spectrum
  if(nrow(Y)!=nrow(X)||nrow(Y)!=nrow(C))stop("Y/X/C row-count mismatch")
  if(ncol(Y)!=2L)stop("Need C0/C10")
  if(is.null(colnames(Y)))colnames(Y)<-c("C0","C10")
  jj<-match(c("C0","C10"),colnames(Y));if(anyNA(jj))stop("Y lacks C0/C10");Y<-Y[,jj,drop=FALSE]
  if(is.null(spec$V)||is.null(spec$s)||is.null(spec$lambda)||is.null(spec$denominator))stop("Malformed precomputed feature spectrum")
  if(nrow(spec$V)!=ncol(X)||length(spec$s)!=ncol(spec$V)||length(spec$lambda)!=ncol(spec$V))stop("Spectrum/feature dimensions mismatch")
  qrC<-qr(C);if(qrC$rank!=ncol(C))stop("Fixed-effect design is rank deficient")
  n_eff<-nrow(Y)-qrC$rank;Yr<-qr.resid(qrC,Y);Xr<-qr.resid(qrC,X)
  XtY<-crossprod(Xr,Yr);Z<-sweep(crossprod(spec$V,XtY),1L,spec$s,"/");colnames(Z)<-c("C0","C10")
  Yperp<-.bu_blup_symm(crossprod(Yr)-crossprod(Z));n_perp<-n_eff-length(spec$lambda);if(n_perp<0L)stop("Negative n_perp")
  md<-c(list(model_type="bivariate",traits=c("C0","C10"),contrasts=list(incident_0to10=c(-1,1)),n=nrow(Y),n_eff=n_eff,
             kernel_trace_remainder=sum(spec$lambda)/n_eff,feature_kernel_denominator=spec$denominator,feature_rank=length(spec$lambda),precomputed_feature_spectrum=TRUE),metadata)
  input<-list(Z=Z,Yperp=Yperp,lambda=as.numeric(spec$lambda),n_perp=as.integer(n_perp),A_removed=matrix(numeric(0),nrow=length(spec$lambda),ncol=0L),Q_fixed=matrix(numeric(0),nrow=length(spec$lambda),ncol=0L),metadata=md)
  validate_multivariate_input(input);list(input=input,spectrum=spec,qrC=qrC,Y_residual=Yr)
}

fit_bivariate_unbounded_feature_blup_from_spectrum <- function(Y_C0_C10,X,C,spectrum,maxit=4000L,metadata=list()) {
  built<-build_bivariate_unbounded_fullK_input_from_spectrum(Y_C0_C10,X,C,spectrum,metadata)
  canonical<-fit_bivariate_unbounded_lowrank_reml(built$input,reference_fit=NULL,maxit=maxit)
  if(!isTRUE(canonical$fit$fit_ok))stop("Bivariate unbounded low-rank REML did not converge cleanly")
  spec<-built$spectrum;fitD<-canonical$fit;ZD<-as.matrix(canonical$input_interval$Z);Sp<-as.matrix(fitD$Sigma_P);Se<-as.matrix(fitD$Sigma_E)
  Q<-matrix(0,nrow=length(spec$lambda),ncol=2L)
  for(j in seq_along(spec$lambda)){A<-Se+spec$lambda[j]*Sp;sol<-tryCatch(solve(A,ZD[j,]),error=function(e)NULL);if(is.null(sol)||any(!is.finite(sol)))stop("Failed BLUP spectral block");Q[j,]<-as.numeric(Sp%*%sol)}
  beta_interval<-spec$V%*%sweep(Q,1L,spec$s,"*")/spec$denominator;colnames(beta_interval)<-c("D0_10","C0")
  beta_cumulative<-beta_interval%*%solve(canonical$basis$T);colnames(beta_cumulative)<-c("C0","C10")
  list(canonical_fit=canonical,fit=fitD,input_cumulative=built$input,input_interval=canonical$input_interval,beta_interval=beta_interval,beta_cumulative=beta_cumulative,beta_incident=as.numeric(beta_interval[,"D0_10"]),spectrum=spec,qrC=built$qrC,n_eff=nrow(Y_C0_C10)-built$qrC$rank,n_perp=built$input$n_perp,denominator=spec$denominator,component_variance_incident_coefficient=as.numeric(Sp[1,1]),residual_variance_incident=as.numeric(Se[1,1]),min_total_factor=fitD$min_total_factor,estimator="bivariate_unbounded_lowrank_REML_C0_C10minusC0")
}
