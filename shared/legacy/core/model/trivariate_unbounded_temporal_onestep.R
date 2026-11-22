# ============================================================
# One-step unbounded temporal correlation estimator (v9)
# ============================================================
#
# PURPOSE
# -------
# Estimate the normalized early/late kernel-component covariance
#
#   r = P12 / sqrt(P11 P22)
#
# without imposing |r|<=1 and without globally optimizing the enlarged
# indefinite-component likelihood.  The estimator starts from the stable
# PSD trivariate REML fit and takes ONE Fisher/AI scoring correction in the
# raw 12-dimensional covariance coordinates.  The reported r estimate is
# the first-order scalar update
#
#   r_1step = r_0 + grad(r)' delta_theta,
#   delta_theta = - I^{-1} grad(NLL).
#
# This is deliberately a local estimating-equation estimator.  The corrected
# scalar r is allowed outside [-1,1].  We do NOT require the fully corrected
# covariance matrix to remain a legal global covariance model; doing so would
# reintroduce truncation.  Feasibility of the exact full correction is retained
# only as a diagnostic.
#
# Source, in order:
#   model/lowrank_multivariate_reml.R
#   model/unbounded_lowrank_reml.R
#   model/trivariate_unbounded_temporal_inference.R
# before this file.

trivariate_unbounded_onestep_symm <- function(x) (as.matrix(x)+t(as.matrix(x)))/2

.trivariate_unbounded_onestep_require <- function(input, fit) {
  trivariate_unbounded_temporal_require(input,fit)
  P <- trivariate_unbounded_onestep_symm(fit$Sigma_P)
  if (!is.finite(P[1,1]) || !is.finite(P[2,2]) || P[1,1]<=0 || P[2,2]<=0)
    stop("One-step r requires positive early/late component marginals in the base fit")
  invisible(TRUE)
}

# NLL gradient in RAW symmetric covariance coordinates:
#   P11,P12,P13,P22,P23,P33,E11,E12,E13,E22,E23,E33.
# Off-diagonal basis matrices contain both symmetric entries, so the returned
# gradient is already the derivative with respect to the unique raw parameter.
trivariate_unbounded_temporal_raw_nll_gradient <- function(input, fit, factor_floor=1e-12) {
  .trivariate_unbounded_onestep_require(input,fit)
  P <- trivariate_unbounded_onestep_symm(fit$Sigma_P)
  E <- trivariate_unbounded_onestep_symm(fit$Sigma_E)
  Z <- as.matrix(input$Z)
  Yperp <- trivariate_unbounded_onestep_symm(input$Yperp)
  lambda <- as.numeric(input$lambda)

  R <- tryCatch(chol(E),error=function(e)NULL)
  if (is.null(R)) stop("Residual covariance is not positive definite")
  W <- forwardsolve(t(R),diag(3))
  eg <- eigen(trivariate_unbounded_onestep_symm(W%*%P%*%t(W)),symmetric=TRUE)
  Tm <- t(W)%*%eg$vectors
  sc <- 1 + outer(lambda,eg$values)
  if (any(!is.finite(sc)) || min(sc)<=factor_floor)
    stop("Base fit is outside the one-step total-covariance domain")

  V <- ((Z%*%Tm)/sc)%*%t(Tm)
  Ei <- chol2inv(R)
  GP <- .5*(
    Tm%*%diag(colSums(sc^-1*lambda),3)%*%t(Tm) -
      crossprod(V*sqrt(lambda))
  )
  GE <- .5*(
    Tm%*%diag(colSums(sc^-1),3)%*%t(Tm) -
      crossprod(V) + input$n_perp*Ei - Ei%*%Yperp%*%Ei
  )

  B <- .trivariate_unbounded_sym_basis3()
  c(
    vapply(B,function(M)sum(GP*M),numeric(1)),
    vapply(B,function(M)sum(GE*M),numeric(1))
  )
}

# Expected Fisher or average-information matrix in the same RAW coordinates.
trivariate_unbounded_temporal_raw_information <- function(input, fit,
                                             method=c("Fisher","AI"),
                                             factor_floor=1e-12) {
  method <- match.arg(method)
  .trivariate_unbounded_onestep_require(input,fit)
  P <- trivariate_unbounded_onestep_symm(fit$Sigma_P)
  E <- trivariate_unbounded_onestep_symm(fit$Sigma_E)
  dg <- .trivariate_unbounded_temporal_r_nll_from_covariances(
    input,P,E,TRUE,factor_floor=factor_floor
  )
  if (!is.finite(dg$nll) || !is.finite(dg$min_total_factor) ||
      dg$min_total_factor<=factor_floor)
    stop("Invalid total covariance at the one-step base fit")

  Z <- as.matrix(input$Z)
  Yperp <- trivariate_unbounded_onestep_symm(input$Yperp)
  lambda <- as.numeric(input$lambda)
  B <- .trivariate_unbounded_sym_basis3()
  I <- matrix(0,12L,12L)

  for (j in seq_along(lambda)) {
    lam <- lambda[j]
    A <- trivariate_unbounded_onestep_symm(E+lam*P)
    Ai <- tryCatch(solve(A),error=function(e)NULL)
    if (is.null(Ai) || any(!is.finite(Ai)))
      stop("Singular total covariance in one-step information at direction ",j)

    if (method=="Fisher") {
      D <- c(lapply(B,function(M)lam*M),B)
      for (a in seq_len(12L)) for (b in a:12L) {
        v <- .5*sum(diag(Ai%*%D[[a]]%*%Ai%*%D[[b]]))
        I[a,b] <- I[a,b]+v
        if (a!=b) I[b,a] <- I[b,a]+v
      }
    } else {
      q <- Ai%*%Z[j,]
      H0 <- vapply(B,function(M)as.numeric(M%*%q),numeric(3L))
      H <- cbind(lam*H0,H0)
      I <- I + .5*crossprod(H,Ai%*%H)
    }
  }

  Ei <- tryCatch(solve(E),error=function(e)NULL)
  if (is.null(Ei) || any(!is.finite(Ei))) stop("Residual covariance is singular")
  if (method=="Fisher") {
    if (input$n_perp>0) {
      for (a in 1:6) for (b in a:6) {
        v <- .5*input$n_perp*sum(diag(Ei%*%B[[a]]%*%Ei%*%B[[b]]))
        aa <- a+6L; bb <- b+6L
        I[aa,bb] <- I[aa,bb]+v
        if (aa!=bb) I[bb,aa] <- I[bb,aa]+v
      }
    }
  } else {
    Wperp <- Ei%*%Yperp%*%Ei
    for (a in 1:6) for (b in a:6) {
      v <- .5*sum(diag(B[[a]]%*%Ei%*%B[[b]]%*%Wperp))
      aa <- a+6L; bb <- b+6L
      I[aa,bb] <- I[aa,bb]+v
      if (aa!=bb) I[bb,aa] <- I[bb,aa]+v
    }
  }
  trivariate_unbounded_onestep_symm(I)
}

# Stable inverse on a correlation-scaled information matrix.  No ridge is used
# for the primary one-step estimator: if the information is not full rank, that
# is reported rather than hidden by regularization.
.trivariate_unbounded_onestep_information_inverse <- function(I, rel_tol=1e-10) {
  I <- trivariate_unbounded_onestep_symm(I)
  dd <- diag(I)
  if (any(!is.finite(dd)) || any(dd<=0))
    return(list(ok=FALSE,error="non-positive information diagonal"))
  d <- sqrt(dd)
  C <- sweep(sweep(I,1,d,"/"),2,d,"/")
  ee <- tryCatch(eigen(trivariate_unbounded_onestep_symm(C),symmetric=TRUE),error=function(e)NULL)
  if (is.null(ee) || any(!is.finite(ee$values)))
    return(list(ok=FALSE,error="information eigendecomposition failed"))
  vals <- as.numeric(ee$values)
  vmax <- max(abs(vals),1)
  tol <- rel_tol*vmax
  keep <- vals>tol
  rank <- sum(keep)
  if (rank<length(vals))
    return(list(ok=FALSE,error=paste0("information rank deficient: ",rank,"/",length(vals)),
                rank=rank,min_scaled_eigen=min(vals),condition=Inf,tolerance=tol))
  Cinv <- ee$vectors%*%diag(1/vals,nrow=length(vals))%*%t(ee$vectors)
  V <- sweep(sweep(Cinv,1,d,"/"),2,d,"/")
  V <- trivariate_unbounded_onestep_symm(V)
  list(ok=TRUE,vcov=V,rank=rank,
       min_scaled_eigen=min(vals),max_scaled_eigen=max(vals),
       condition=max(vals)/min(vals),tolerance=tol)
}

trivariate_unbounded_temporal_r_gradient_raw <- function(P) {
  P <- trivariate_unbounded_onestep_symm(P)
  p11 <- P[1,1]; p22 <- P[2,2]; p12 <- P[1,2]
  if (!is.finite(p11) || !is.finite(p22) || p11<=0 || p22<=0)
    stop("r gradient requires positive early/late marginals")
  r <- p12/sqrt(p11*p22)
  c(-.5*r/p11, 1/sqrt(p11*p22), 0, -.5*r/p22, 0, 0,
    rep(0,6))
}

.trivariate_unbounded_onestep_apply_raw_delta <- function(S,delta6) {
  trivariate_unbounded_onestep_symm(S + unbounded_reml_unpack_raw_sym(delta6,3L))
}

trivariate_unbounded_temporal_onestep_r <- function(input, base_fit,
                                       preferred_method=c("Fisher","AI"),
                                       factor_floor=1e-12,
                                       information_rel_tol=1e-10) {
  .trivariate_unbounded_onestep_require(input,base_fit)
  preferred_method <- match.arg(preferred_method)
  P0 <- trivariate_unbounded_onestep_symm(base_fit$Sigma_P)
  E0 <- trivariate_unbounded_onestep_symm(base_fit$Sigma_E)
  dg0 <- .trivariate_unbounded_temporal_r_nll_from_covariances(
    input,P0,E0,TRUE,factor_floor=factor_floor
  )
  r0 <- P0[1,2]/sqrt(P0[1,1]*P0[2,2])
  gr <- trivariate_unbounded_temporal_r_gradient_raw(P0)
  g <- trivariate_unbounded_temporal_raw_nll_gradient(input,base_fit,factor_floor)

  methods <- unique(c(preferred_method,if(preferred_method=="Fisher")"AI" else "Fisher"))
  chosen <- NULL; errors <- character()
  for (method in methods) {
    I <- tryCatch(trivariate_unbounded_temporal_raw_information(input,base_fit,method,factor_floor),error=function(e)e)
    if (inherits(I,"error")) {
      errors <- c(errors,paste0(method,": ",conditionMessage(I))); next
    }
    inv <- .trivariate_unbounded_onestep_information_inverse(I,information_rel_tol)
    if (!isTRUE(inv$ok)) {
      errors <- c(errors,paste0(method,": ",inv$error)); next
    }
    chosen <- list(method=method,I=I,inv=inv)
    break
  }
  if (is.null(chosen)) {
    return(list(
      point_ok=FALSE,se_ok=FALSE,r_base=r0,r_onestep=NA_real_,r_se=NA_real_,
      failure_reason=paste(errors,collapse="; "),base_nll=dg0$nll,
      base_min_total_factor=dg0$min_total_factor,base_min_eig_component=dg0$min_eig_component
    ))
  }

  V <- chosen$inv$vcov
  delta <- -as.numeric(V%*%g)
  correction <- sum(gr*delta)
  r1 <- as.numeric(r0+correction)
  var_r <- as.numeric(t(gr)%*%V%*%gr)
  se_r <- if(is.finite(var_r) && var_r>0) sqrt(var_r) else NA_real_
  point_ok <- is.finite(r1)
  se_ok <- point_ok && is.finite(se_r) && se_r>0

  # Exact full-covariance one-step update is DIAGNOSTIC ONLY.  The primary
  # scalar estimator above is not rejected if this diagnostic covariance is
  # outside the global likelihood domain.
  P1 <- .trivariate_unbounded_onestep_apply_raw_delta(P0,delta[1:6])
  E1 <- .trivariate_unbounded_onestep_apply_raw_delta(E0,delta[7:12])
  r_exact <- if(P1[1,1]>0 && P1[2,2]>0)
    P1[1,2]/sqrt(P1[1,1]*P1[2,2]) else NA_real_
  dg1 <- tryCatch(.trivariate_unbounded_temporal_r_nll_from_covariances(
    input,P1,E1,TRUE,factor_floor=factor_floor
  ),error=function(e)NULL)

  z1 <- if(se_ok)(r1-1)/se_r else NA_real_
  p1 <- if(is.finite(z1))2*pnorm(-abs(z1)) else NA_real_
  score_quad <- as.numeric(t(g)%*%V%*%g)
  se_theta <- sqrt(pmax(diag(V),0))
  step_z <- abs(delta)/pmax(se_theta,.Machine$double.xmin)

  list(
    point_ok=point_ok,se_ok=se_ok,
    method=chosen$method,
    r_base=r0,r_onestep=r1,r_correction=correction,
    r_se=se_r,r_CI_low=if(se_ok)r1-1.96*se_r else NA_real_,
    r_CI_high=if(se_ok)r1+1.96*se_r else NA_real_,
    z_r_equal_1=z1,p_r_equal_1=p1,
    estimate_outside_unit_interval=if(point_ok)abs(r1)>1 else NA,
    raw_nll_gradient=g,raw_information=chosen$I,vcov=V,delta=delta,
    information_rank=chosen$inv$rank,
    information_condition=chosen$inv$condition,
    information_min_scaled_eigen=chosen$inv$min_scaled_eigen,
    score_quadratic=score_quad,
    score_norm=sqrt(max(score_quad,0)),
    max_parameter_step_z=max(step_z[is.finite(step_z)]),
    r_correction_se_units=if(se_ok)abs(correction)/se_r else NA_real_,
    base_nll=dg0$nll,
    base_min_total_factor=dg0$min_total_factor,
    base_min_eig_component=dg0$min_eig_component,
    exact_updated_r=r_exact,
    exact_updated_P11=P1[1,1],exact_updated_P22=P1[2,2],
    exact_updated_min_total_factor=if(is.null(dg1))NA_real_ else dg1$min_total_factor,
    exact_updated_nll=if(is.null(dg1))NA_real_ else dg1$nll,
    exact_updated_global_covariance_valid=!is.null(dg1) && is.finite(dg1$nll) && dg1$min_total_factor>factor_floor,
    failure_reason=if(point_ok)"" else "non-finite one-step scalar estimate"
  )
}

trivariate_unbounded_temporal_onestep_summary <- function(x) {
  get1 <- function(name,default=NA) {
    z <- x[[name]]
    if(is.null(z) || !length(z)) default else z[1]
  }
  data.frame(
    estimator="one_step_unbounded_r_v9",
    information_method=as.character(get1("method",NA_character_)),
    r_point_estimate_ok=isTRUE(get1("point_ok",FALSE)),
    r_se_ok=isTRUE(get1("se_ok",FALSE)),
    r_base_psd=as.numeric(get1("r_base",NA_real_)),
    r_onestep=as.numeric(get1("r_onestep",NA_real_)),
    r_correction=as.numeric(get1("r_correction",NA_real_)),
    r_se=as.numeric(get1("r_se",NA_real_)),
    r_CI_low=as.numeric(get1("r_CI_low",NA_real_)),
    r_CI_high=as.numeric(get1("r_CI_high",NA_real_)),
    z_r_equal_1=as.numeric(get1("z_r_equal_1",NA_real_)),
    p_r_equal_1=as.numeric(get1("p_r_equal_1",NA_real_)),
    estimate_outside_unit_interval=as.logical(get1("estimate_outside_unit_interval",NA)),
    information_rank=as.integer(get1("information_rank",NA_integer_)),
    information_condition=as.numeric(get1("information_condition",NA_real_)),
    information_min_scaled_eigen=as.numeric(get1("information_min_scaled_eigen",NA_real_)),
    score_quadratic=as.numeric(get1("score_quadratic",NA_real_)),
    score_norm=as.numeric(get1("score_norm",NA_real_)),
    max_parameter_step_z=as.numeric(get1("max_parameter_step_z",NA_real_)),
    r_correction_se_units=as.numeric(get1("r_correction_se_units",NA_real_)),
    base_nll=as.numeric(get1("base_nll",NA_real_)),
    base_min_total_factor=as.numeric(get1("base_min_total_factor",NA_real_)),
    base_min_eig_component=as.numeric(get1("base_min_eig_component",NA_real_)),
    exact_updated_r=as.numeric(get1("exact_updated_r",NA_real_)),
    exact_updated_P11=as.numeric(get1("exact_updated_P11",NA_real_)),
    exact_updated_P22=as.numeric(get1("exact_updated_P22",NA_real_)),
    exact_updated_min_total_factor=as.numeric(get1("exact_updated_min_total_factor",NA_real_)),
    exact_updated_nll=as.numeric(get1("exact_updated_nll",NA_real_)),
    exact_updated_global_covariance_valid=as.logical(get1("exact_updated_global_covariance_valid",NA)),
    failure_reason=as.character(get1("failure_reason","")),
    stringsAsFactors=FALSE
  )
}
