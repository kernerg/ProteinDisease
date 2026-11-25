# ============================================================
# trivariate unbounded low-rank REML temporal inference (full-K trivariate interval basis)
# ============================================================
#
# Input basis for variance-magnitude inference:
#   (D0_5, D5_10, C0)
#
# trivariate unbounded low-rank REML estimates the kernel component as an arbitrary symmetric 3x3 matrix.
# The residual covariance and every total spectral covariance
#   Sigma_E + lambda_j Sigma_K
# must remain positive definite.
#
# CURRENT INFERENCE
# -----------------
# * H(0-5), H(5-10), their difference, and the early/late normalized protein
#   covariance are all derived from the SAME unrestricted trivariate trivariate-unbounded
#   fit in (D0_5,D5_10,C0).
# * When the two interval component marginals are positive,
#       r = Sigma_P[1,2] / sqrt(Sigma_P[1,1]*Sigma_P[2,2]).
#   Because Sigma_P is not constrained PSD, finite-sample r estimates are not
#   truncated to [-1,1]. This avoids boundary truncation when averaging across diseases; the
#   population estimand remains a correlation.
# * H0:r=1 is fitted as one smooth restriction in the same trivariate
#   likelihood while leaving the C0 covariances free. The primary disease-
#   level test is a 1-df efficient score test evaluated at this regular null.
#   A global free-vs-null LRT is retained only when the unrestricted likelihood
#   has a regular attained maximum.
#
# The older bounded two-trait correlation functions are retained below only for
# backward compatibility with historical outputs. Production inference calls
# trivariate_unbounded_temporal_unconstrained_r_inference().
#
# Dependencies: source lowrank_multivariate_reml.R, liability_scale.R and
# unbounded_lowrank_reml.R first.

trivariate_unbounded_temporal_symm <- function(x) (as.matrix(x)+t(as.matrix(x)))/2

trivariate_unbounded_temporal_require <- function(input, fit=NULL) {
  validate_multivariate_input(input)
  if (ncol(as.matrix(input$Z)) != 3L) stop("trivariate-unbounded temporal inference requires 3 traits")
  if (ncol(as.matrix(input$A_removed)) != 0L || ncol(as.matrix(input$Q_fixed)) != 0L)
    stop("trivariate-unbounded temporal inference requires the full K=0 model")
  tr <- colnames(as.matrix(input$Z))
  if (is.null(tr) || length(tr) != 3L || anyNA(tr) || any(!nzchar(tr))) {
    tr <- input$metadata$traits
  }
  tr <- as.character(tr)
  if (!identical(tr,c("D0_5","D5_10","C0")))
    stop("Expected trivariate-unbounded trait order D0_5,D5_10,C0; found: ",paste(tr,collapse=","))
  if (!is.null(fit)) {
    if (!identical(as.integer(fit$n_traits),3L)) stop("Fit is not trivariate")
    dg <- unbounded_reml_fullK_nll_from_covariances(input,fit$Sigma_P,fit$Sigma_E,TRUE)
    if (!is.finite(dg$nll) || dg$min_total_factor <= 0)
      stop("Saved trivariate-unbounded fit does not define a valid total covariance")
  }
  invisible(TRUE)
}

.trivariate_unbounded_sym_basis3 <- function() {
  E <- vector("list",6L)
  E[[1]] <- matrix(c(1,0,0, 0,0,0, 0,0,0),3,3,byrow=TRUE)
  E[[2]] <- matrix(c(0,1,0, 1,0,0, 0,0,0),3,3,byrow=TRUE)
  E[[3]] <- matrix(c(0,0,1, 0,0,0, 1,0,0),3,3,byrow=TRUE)
  E[[4]] <- matrix(c(0,0,0, 0,1,0, 0,0,0),3,3,byrow=TRUE)
  E[[5]] <- matrix(c(0,0,0, 0,0,1, 0,1,0),3,3,byrow=TRUE)
  E[[6]] <- matrix(c(0,0,0, 0,0,0, 0,0,1),3,3,byrow=TRUE)
  E
}

.trivariate_unbounded_safe_information_inverse <- function(x) {
  x <- trivariate_unbounded_temporal_symm(x)
  ee <- eigen(x,symmetric=TRUE)
  vals <- as.numeric(ee$values)
  scale <- max(abs(vals),1)
  tol <- scale*length(vals)*.Machine$double.eps
  keep <- vals > tol
  V <- tryCatch(solve(x),error=function(e) {
    inv <- ifelse(vals>tol,1/vals,0)
    ee$vectors %*% diag(inv,nrow=length(inv)) %*% t(ee$vectors)
  })
  V <- trivariate_unbounded_temporal_symm(V)
  list(vcov=V,rank=sum(keep),
       condition_number=if(any(keep))max(vals[keep])/min(vals[keep]) else Inf,
       min_eigenvalue=min(vals),max_eigenvalue=max(vals),tolerance=tol)
}

# Average-information covariance on the raw unique elements of Sigma_K and
# Sigma_E in the CURRENT D0_5,D5_10,C0 basis.  The calculation depends only on
# valid total covariance matrices, not on Sigma_K being PSD.
trivariate_unbounded_temporal_ai_vcov <- function(input, fit) {
  trivariate_unbounded_temporal_require(input,fit)
  Z <- as.matrix(input$Z)
  Yperp <- trivariate_unbounded_temporal_symm(input$Yperp)
  lambda <- as.numeric(input$lambda)
  Sp <- trivariate_unbounded_temporal_symm(fit$Sigma_P)
  Se <- trivariate_unbounded_temporal_symm(fit$Sigma_E)
  E <- .trivariate_unbounded_sym_basis3()
  AI <- matrix(0,12L,12L)

  for (j in seq_along(lambda)) {
    lam <- lambda[j]
    A <- trivariate_unbounded_temporal_symm(Se+lam*Sp)
    Ai <- tryCatch(solve(A),error=function(e)NULL)
    if (is.null(Ai) || any(!is.finite(Ai)))
      stop("Singular total covariance in trivariate-unbounded AI calculation at direction ",j)
    q <- Ai %*% Z[j,]
    H0 <- vapply(E,function(B)as.numeric(B %*% q),numeric(3L))
    H <- cbind(lam*H0,H0)
    AI <- AI + 0.5*crossprod(H,Ai %*% H)
  }

  Sei <- tryCatch(solve(Se),error=function(e)NULL)
  if (is.null(Sei) || any(!is.finite(Sei))) stop("Residual covariance is singular")
  Wperp <- Sei %*% Yperp %*% Sei
  for (a in 1:6) for (b in a:6) {
    value <- 0.5*sum(diag(E[[a]] %*% Sei %*% E[[b]] %*% Wperp))
    aa <- a+6L; bb <- b+6L
    AI[aa,bb] <- AI[aa,bb]+value
    if (aa!=bb) AI[bb,aa] <- AI[bb,aa]+value
  }
  AI <- trivariate_unbounded_temporal_symm(AI)
  inv <- .trivariate_unbounded_safe_information_inverse(AI)
  nm <- c("VK_D05","CovK_D05_D510","CovK_D05_C0","VK_D510","CovK_D510_C0","VK_C0",
          "VE_D05","CovE_D05_D510","CovE_D05_C0","VE_D510","CovE_D510_C0","VE_C0")
  dimnames(AI) <- list(nm,nm); dimnames(inv$vcov) <- list(nm,nm)
  c(list(AI=AI),inv)
}

.trivariate_unbounded_scale <- function(metadata, interval, liability_model) {
  tab <- .as_scale_table(metadata$liability_scales)
  hit <- tab[as.character(tab$interval)==as.character(interval) &
             as.character(tab$liability_model)==as.character(liability_model),,drop=FALSE]
  if (nrow(hit)!=1L) stop("Expected one liability scale for ",interval," / ",liability_model)
  sc <- as.numeric(hit$scale[1])
  if (!isTRUE(as.logical(hit$scale_valid[1])) || !is.finite(sc) || sc<=0)
    stop("Invalid liability scale for ",interval)
  sc
}

# Direct magnitude inference in trivariate-unbounded coordinates.  The primary change is
# late minus early.  We retain BOTH the two-sided H0: delta=0 test and the
# directional one-sided tests.  The normalized component covariance is kept as
# a diagnostic only; it is not called a correlation because trivariate unbounded low-rank REML may be
# indefinite.
trivariate_unbounded_temporal_interval_inference <- function(input, fit, ai_result,
                                                early_interval="0-5 years",
                                                late_interval="5-10 years",
                                                liability_model="age_linear") {
  trivariate_unbounded_temporal_require(input,fit)
  meta <- input$metadata
  s1 <- .trivariate_unbounded_scale(meta,early_interval,liability_model)
  s2 <- .trivariate_unbounded_scale(meta,late_interval,liability_model)
  kt <- as.numeric(meta$kernel_trace_remainder)
  if (!is.finite(kt) || kt<=0) kt <- sum(as.numeric(input$lambda))/(length(input$lambda)+input$n_perp)
  if (!is.finite(kt) || kt<=0) stop("Invalid kernel trace")

  Sp <- trivariate_unbounded_temporal_symm(fit$Sigma_P)
  Se <- trivariate_unbounded_temporal_symm(fit$Sigma_E)
  theta <- c(p11=Sp[1,1],p12=Sp[1,2],p22=Sp[2,2],e11=Se[1,1],e12=Se[1,2],e22=Se[2,2])

  # Select the first 2x2 interval block from the raw 12-parameter AI covariance.
  sel <- c(1L,2L,4L,7L,8L,10L)
  Vtheta <- trivariate_unbounded_temporal_symm(ai_result$vcov[sel,sel,drop=FALSE])
  dimnames(Vtheta) <- list(names(theta),names(theta))

  vp1 <- kt*theta["p11"]; vp2 <- kt*theta["p22"]
  den1 <- vp1+theta["e11"]; den2 <- vp2+theta["e22"]
  H1 <- if (is.finite(den1)&&den1>0) s1*vp1/den1 else NA_real_
  H2 <- if (is.finite(den2)&&den2>0) s2*vp2/den2 else NA_real_
  if (!all(is.finite(c(H1,H2)))) stop("Non-finite interval liability estimate")
  delta <- H2-H1

  # Analytic gradients for robust covariance-aware Wald inference.
  g1 <- setNames(rep(0,6),names(theta)); g2 <- g1
  g1["p11"] <- s1*kt*theta["e11"]/(den1^2)
  g1["e11"] <- -s1*vp1/(den1^2)
  g2["p22"] <- s2*kt*theta["e22"]/(den2^2)
  g2["e22"] <- -s2*vp2/(den2^2)
  gd <- g2-g1
  var1 <- as.numeric(t(g1)%*%Vtheta%*%g1)
  var2 <- as.numeric(t(g2)%*%Vtheta%*%g2)
  cov12 <- as.numeric(t(g1)%*%Vtheta%*%g2)
  vard <- as.numeric(t(gd)%*%Vtheta%*%gd)
  se1 <- sqrt(pmax(var1,0)); se2 <- sqrt(pmax(var2,0)); sed <- sqrt(pmax(vard,0))
  zd <- if (is.finite(sed)&&sed>0) delta/sed else NA_real_
  p_gt0 <- if (is.finite(zd)) pnorm(zd,lower.tail=FALSE) else NA_real_
  p_lt0 <- if (is.finite(zd)) pnorm(zd,lower.tail=TRUE) else NA_real_
  p_2s <- if (is.finite(zd)) 2*pnorm(-abs(zd)) else NA_real_

  dnorm_valid <- is.finite(theta["p11"])&&is.finite(theta["p22"])&&
    theta["p11"]>0&&theta["p22"]>0
  dnorm <- if (dnorm_valid) theta["p12"]/sqrt(theta["p11"]*theta["p22"]) else NA_real_

  row <- data.frame(
    H_0to5=H1,SE_H_0to5=se1,CI_low_H_0to5=H1-1.96*se1,CI_high_H_0to5=H1+1.96*se1,
    H_5to10=H2,SE_H_5to10=se2,CI_low_H_5to10=H2-1.96*se2,CI_high_H_5to10=H2+1.96*se2,
    cov_H_0to5_5to10=cov12,
    delta_late_minus_early=delta,SE_delta_late_minus_early=sed,z_delta_late_minus_early=zd,
    p_delta_late_gt_early=p_gt0,p_delta_late_lt_early=p_lt0,p_delta_two_sided=p_2s,
    D_normalized_component_covariance=dnorm,
    D_normalized_component_covariance_valid=dnorm_valid,
    kernel_component_0to5=theta["p11"],kernel_covariance_early_late=theta["p12"],
    kernel_component_5to10=theta["p22"],residual_0to5=theta["e11"],
    residual_covariance_early_late=theta["e12"],residual_5to10=theta["e22"],
    liability_model=liability_model,scale_0to5=s1,scale_5to10=s2,kernel_trace=kt,
    stringsAsFactors=FALSE
  )
  list(row=row,theta=theta,theta_vcov=Vtheta,
       gradients=list(H_0to5=g1,H_5to10=g2,delta_late_minus_early=gd))
}

# ------------------------------------------------------------------
# Correlation-valid interval model for rP/rG
# ------------------------------------------------------------------

# Retain only the two incident interval traits.  This intentionally removes C0
# from the correlation model so H0: rho=1 constrains ONLY the early/late
# correlation and does not impose proportional C0 cross-covariances.
trivariate_unbounded_temporal_interval_pair_input <- function(input) {
  trivariate_unbounded_temporal_require(input)
  out <- input
  out$Z <- as.matrix(input$Z)[,1:2,drop=FALSE]
  out$Yperp <- trivariate_unbounded_temporal_symm(as.matrix(input$Yperp)[1:2,1:2,drop=FALSE])
  colnames(out$Z) <- c("D0_5","D5_10")
  dimnames(out$Yperp) <- list(c("D0_5","D5_10"),c("D0_5","D5_10"))
  if (is.null(out$metadata)) out$metadata <- list()
  out$metadata$traits <- c("D0_5","D5_10")
  out$metadata$model_type <- "bivariate_interval_correlation"
  validate_multivariate_input(out)
  out
}

.trivariate_unbounded_corr_component <- function(log_v1, log_v2, rho=NULL, rho_fixed=NULL) {
  v1 <- exp(log_v1)
  v2 <- exp(log_v2)
  rho_use <- if (!is.null(rho_fixed)) as.numeric(rho_fixed) else as.numeric(rho)
  if (!is.finite(rho_use) || rho_use < -1 || rho_use > 1) stop("Invalid correlation")
  cv <- rho_use*sqrt(v1*v2)
  matrix(c(v1,cv,cv,v2),2,2,byrow=TRUE)
}

.trivariate_unbounded_corr_parscale_residual <- function(S0) {
  c(1, sqrt(max(S0[2,2],1e-8)), 1)
}

.trivariate_unbounded_corr_optimize <- function(starts, labels, nll, lower, upper, parscale, n_eff, maxit) {
  valid <- vapply(starts,function(st){v<-nll(st);is.finite(v)&&v<1e99},logical(1))
  starts <- starts[valid]; labels <- labels[valid]
  if (!length(starts)) stop("No valid interval-correlation optimizer starts")
  initial_nll <- vapply(starts,nll,numeric(1))
  fits <- lapply(starts,function(st) tryCatch(
    optim(par=pmin(pmax(st,lower),upper),fn=nll,method="L-BFGS-B",lower=lower,upper=upper,
          control=list(maxit=maxit,parscale=parscale,fnscale=n_eff,ndeps=rep(1e-5,length(st)))),
    error=function(e)e))
  optimized_nll <- vapply(fits,function(f)if(inherits(f,"error"))Inf else nll(f$par),numeric(1))

  candidate_par <- starts
  candidate_nll <- initial_nll
  candidate_label <- paste0(labels,"_initial")
  candidate_conv <- rep(NA_integer_,length(starts))
  for (i in seq_along(fits)) if (!inherits(fits[[i]],"error") && is.finite(optimized_nll[i])) {
    candidate_par[[length(candidate_par)+1L]] <- fits[[i]]$par
    candidate_nll <- c(candidate_nll,optimized_nll[i])
    candidate_label <- c(candidate_label,paste0(labels[i],"_optim"))
    candidate_conv <- c(candidate_conv,as.integer(fits[[i]]$convergence))
  }
  good <- is.finite(candidate_nll)&candidate_nll<1e99
  if (!any(good)) stop("All interval-correlation optimizer starts failed")
  idx <- which(good)[which.min(candidate_nll[good])]
  list(
    par=candidate_par[[idx]],nll=candidate_nll[idx],winner=candidate_label[idx],
    convergence=candidate_conv[idx],
    starts=data.frame(start=seq_along(starts),label=labels,initial_nll=initial_nll,
                      optimized_nll=ifelse(is.finite(optimized_nll),optimized_nll,NA_real_),
                      convergence=vapply(fits,function(f)if(inherits(f,"error"))999L else as.integer(f$convergence),integer(1)),
                      stringsAsFactors=FALSE)
  )
}

# Optimize all nuisance parameters at a FIXED temporal correlation rho.
# This is used both for H0: rho=1 and for the profile-likelihood SE.
.trivariate_unbounded_fit_interval_correlation_fixed_rho <- function(x, rho_fixed, start_fit=NULL,
                                                        maxit=1200L, label_prefix="profile") {
  rho_fixed <- as.numeric(rho_fixed)
  if (!is.finite(rho_fixed) || rho_fixed < -1 || rho_fixed > 1)
    stop("rho_fixed must be in [-1,1]")
  Z <- as.matrix(x$Z); Yperp <- trivariate_unbounded_temporal_symm(x$Yperp)
  n_eff <- length(x$lambda)+x$n_perp
  kt <- sum(as.numeric(x$lambda))/n_eff
  S0 <- trivariate_unbounded_temporal_symm((crossprod(Z)+Yperp)/n_eff)
  tiny <- max(1e-10,1e-6*max(diag(S0)))

  if (!is.null(start_fit) && !is.null(start_fit$Sigma_P) && !is.null(start_fit$Sigma_E)) {
    v1_0 <- max(as.numeric(start_fit$Sigma_P[1,1]),tiny)
    v2_0 <- max(as.numeric(start_fit$Sigma_P[2,2]),tiny)
    Se0 <- unbounded_reml_pd_floor(start_fit$Sigma_E)
  } else {
    v1_0 <- max(as.numeric(S0[1,1])/(1+kt),tiny)
    v2_0 <- max(as.numeric(S0[2,2])/(1+kt),tiny)
    Sp0 <- .trivariate_unbounded_corr_component(log(v1_0),log(v2_0),rho_fixed=rho_fixed)
    Se0 <- unbounded_reml_pd_floor(S0-kt*Sp0)
  }

  nll <- function(par) {
    Sp <- .trivariate_unbounded_corr_component(par[1],par[2],rho_fixed=rho_fixed)
    Se <- unpack_cov(par[2+seq_len(3L)],2L)
    v <- unbounded_reml_fullK_nll_from_covariances(x,Sp,Se)
    if (is.finite(v)) v else 1e100
  }
  lower <- c(-25,-25,-15,-5,-15)
  upper <- c(  3,  3,  3, 5,  3)
  parscale <- c(1,1,.trivariate_unbounded_corr_parscale_residual(S0))

  starts <- list(); labels <- character()
  for (sf in c(.5,.8,1,1.25,2)) {
    vv1 <- v1_0*sf; vv2 <- v2_0*sf
    Sp <- .trivariate_unbounded_corr_component(log(vv1),log(vv2),rho_fixed=rho_fixed)
    for (kind in c("start_resid","moment")) {
      Se <- if (kind=="start_resid") Se0 else unbounded_reml_pd_floor(S0-kt*Sp)
      starts[[length(starts)+1L]] <- c(log(vv1),log(vv2),unbounded_reml_pack_cov_exact(Se))
      labels <- c(labels,paste0(label_prefix,"_",kind,"_scale_",sf))
    }
  }
  opt <- .trivariate_unbounded_corr_optimize(starts,labels,nll,lower,upper,parscale,n_eff,maxit)
  Sp <- .trivariate_unbounded_corr_component(opt$par[1],opt$par[2],rho_fixed=rho_fixed)
  Se <- unpack_cov(opt$par[2+seq_len(3L)],2L)
  dg <- unbounded_reml_fullK_nll_from_covariances(x,Sp,Se,TRUE)
  list(
    Sigma_P=Sp,Sigma_E=Se,nll=dg$nll,par=opt$par,rho=rho_fixed,
    fit_ok=is.finite(dg$nll)&&dg$min_total_factor>0,
    min_total_factor=dg$min_total_factor,winner=opt$winner,optimizer_starts=opt$starts
  )
}

# One-sigma profile-likelihood interval for rho, defined by
#   2 * {NLL_profile(rho) - NLL_MLE} = 1.
# At rho=+/-1 only the inward solution exists.  If the one-sigma contour is not
# reached before the opposite legal boundary, that boundary is retained and the
# corresponding side is marked truncated.  The returned profile_se is a local
# one-sigma uncertainty scale suitable for propagation into a fixed-weight mean.
trivariate_unbounded_profile_interval_correlation <- function(corr_fit, maxit=900L,
                                                 target_lrt=1, grid_n=9L,
                                                 root_tol=5e-4, boundary_tol=1e-8) {
  x <- corr_fit$input
  free_fit <- corr_fit$free_fit
  rho_hat <- as.numeric(free_fit$rho)
  nll_hat <- as.numeric(free_fit$nll)
  if (!is.finite(rho_hat) || abs(rho_hat)>1 || !is.finite(nll_hat))
    stop("Invalid free correlation fit for profiling")

  cache <- new.env(parent=emptyenv())
  evals <- data.frame(rho=numeric(),nll=numeric(),lrt=numeric(),fit_ok=logical(),stringsAsFactors=FALSE)
  profile_at <- function(rho) {
    rho <- max(-1,min(1,as.numeric(rho)))
    key <- sprintf("%.10f",rho)
    if (exists(key,envir=cache,inherits=FALSE)) return(get(key,envir=cache,inherits=FALSE))
    ff <- .trivariate_unbounded_fit_interval_correlation_fixed_rho(x,rho,start_fit=free_fit,maxit=maxit,label_prefix="profile")
    lrt <- if (is.finite(ff$nll)) max(0,2*(ff$nll-nll_hat)) else Inf
    ans <- list(rho=rho,nll=ff$nll,lrt=lrt,fit_ok=ff$fit_ok,fit=ff)
    assign(key,ans,envir=cache)
    evals <<- rbind(evals,data.frame(rho=rho,nll=ff$nll,lrt=lrt,fit_ok=ff$fit_ok,stringsAsFactors=FALSE))
    ans
  }

  find_side <- function(direction) {
    bound <- if (direction<0) -1 else 1
    if (abs(rho_hat-bound)<=boundary_tol && direction==sign(bound-rho_hat))
      return(list(value=bound,hit=FALSE,truncated=FALSE))
    if ((direction<0 && rho_hat<=-1+boundary_tol) || (direction>0 && rho_hat>=1-boundary_tol))
      return(list(value=rho_hat,hit=FALSE,truncated=FALSE))
    grid <- seq(rho_hat,bound,length.out=max(3L,as.integer(grid_n)))
    prev_r <- rho_hat; prev_q <- -target_lrt
    bracket <- NULL
    for (rr in grid[-1]) {
      aa <- profile_at(rr)
      q <- aa$lrt-target_lrt
      if (is.finite(q) && q>=0) { bracket <- c(rr,prev_r); break }
      prev_r <- rr; prev_q <- q
    }
    if (is.null(bracket)) return(list(value=bound,hit=FALSE,truncated=TRUE))
    lo <- min(bracket); hi <- max(bracket)
    # Bisection on the monotone local branch.  Warm starts are handled inside
    # each fixed-rho fit by using the unrestricted MLE covariance.
    for (iter in seq_len(18L)) {
      mid <- (lo+hi)/2
      qmid <- profile_at(mid)$lrt-target_lrt
      if (!is.finite(qmid)) qmid <- Inf
      if (direction<0) {
        # farther from rho_hat is the lower endpoint
        if (qmid>=0) lo <- mid else hi <- mid
      } else {
        if (qmid>=0) hi <- mid else lo <- mid
      }
      if (abs(hi-lo)<=root_tol) break
    }
    list(value=(lo+hi)/2,hit=TRUE,truncated=FALSE)
  }

  low <- if (rho_hat<=-1+boundary_tol) list(value=-1,hit=FALSE,truncated=FALSE) else find_side(-1)
  high <- if (rho_hat>=1-boundary_tol) list(value=1,hit=FALSE,truncated=FALSE) else find_side(+1)

  if (rho_hat>=1-boundary_tol) {
    se <- rho_hat-low$value; method <- "upper_boundary_profile_width"
  } else if (rho_hat<=-1+boundary_tol) {
    se <- high$value-rho_hat; method <- "lower_boundary_profile_width"
  } else if (is.finite(low$value) && is.finite(high$value)) {
    se <- (high$value-low$value)/2; method <- "two_sided_profile_half_width"
  } else if (is.finite(low$value)) {
    se <- rho_hat-low$value; method <- "lower_profile_width_only"
  } else if (is.finite(high$value)) {
    se <- high$value-rho_hat; method <- "upper_profile_width_only"
  } else {
    se <- NA_real_; method <- "unavailable"
  }

  evals <- evals[order(evals$rho),,drop=FALSE]
  list(
    r_hat=rho_hat,
    r_profile_1se_low=as.numeric(low$value),
    r_profile_1se_high=as.numeric(high$value),
    r_profile_se=as.numeric(se),
    r_profile_low_hit=isTRUE(low$hit),
    r_profile_high_hit=isTRUE(high$hit),
    r_profile_low_truncated=isTRUE(low$truncated),
    r_profile_high_truncated=isTRUE(high$truncated),
    r_profile_method=method,
    target_lrt=target_lrt,
    evaluations=evals
  )
}

# Fit a genuine correlation model on (D0_5,D5_10).  The trivariate-unbounded trivariate fit
# is used only to seed nuisance variances and residual covariance.  The interval
# variance magnitudes reported in the manuscript remain those from trivariate unbounded low-rank REML.
trivariate_unbounded_fit_interval_correlation <- function(input, trivariate_unbounded_fit, maxit=2000L,
                                             profile=TRUE, profile_maxit=NULL) {
  trivariate_unbounded_temporal_require(input,trivariate_unbounded_fit)
  x <- trivariate_unbounded_temporal_interval_pair_input(input)
  Z <- as.matrix(x$Z); Yperp <- trivariate_unbounded_temporal_symm(x$Yperp)
  n_eff <- length(x$lambda)+x$n_perp
  kt <- sum(as.numeric(x$lambda))/n_eff
  S0 <- trivariate_unbounded_temporal_symm((crossprod(Z)+Yperp)/n_eff)
  SpD <- trivariate_unbounded_temporal_symm(trivariate_unbounded_fit$Sigma_P)[1:2,1:2,drop=FALSE]
  SeD <- trivariate_unbounded_temporal_symm(trivariate_unbounded_fit$Sigma_E)[1:2,1:2,drop=FALSE]
  tiny <- max(1e-10,1e-6*max(diag(S0)))
  v1_0 <- max(SpD[1,1],tiny); v2_0 <- max(SpD[2,2],tiny)
  rho_D <- SpD[1,2]/sqrt(v1_0*v2_0)
  if (!is.finite(rho_D)) rho_D <- 0
  rho_seed <- max(-1,min(1,rho_D))

  lower_free <- c(-25,-25,-1, -15,-5,-15)
  upper_free <- c(  3,  3, 1,   3, 5,  3)
  parscale_free <- c(1,1,1,.trivariate_unbounded_corr_parscale_residual(S0))
  free_nll <- function(par) {
    Sp <- .trivariate_unbounded_corr_component(par[1],par[2],rho=par[3])
    Se <- unpack_cov(par[3+seq_len(3L)],2L)
    v <- unbounded_reml_fullK_nll_from_covariances(x,Sp,Se)
    if (is.finite(v)) v else 1e100
  }

  rho_starts <- unique(c(rho_seed,1,.99,.9,.5,0,-.5,-.9,-.99,-1))
  free_starts <- list(); free_labels <- character()
  add_free <- function(v1,v2,rho,Se,label) {
    rho <- max(-1,min(1,rho))
    st <- c(log(max(v1,tiny)),log(max(v2,tiny)),rho,unbounded_reml_pack_cov_exact(unbounded_reml_pd_floor(Se)))
    free_starts[[length(free_starts)+1L]] <<- st
    free_labels <<- c(free_labels,label)
  }
  for (rr in rho_starts) {
    add_free(v1_0,v2_0,rr,SeD,paste0("D_resid_rho_",format(rr,trim=TRUE)))
    Sp0 <- .trivariate_unbounded_corr_component(log(v1_0),log(v2_0),rho=rr)
    add_free(v1_0,v2_0,rr,unbounded_reml_pd_floor(S0-kt*Sp0),paste0("moment_rho_",format(rr,trim=TRUE)))
  }
  for (sf in c(.5,2)) {
    add_free(v1_0*sf,v2_0*sf,rho_seed,
             unbounded_reml_pd_floor(S0-kt*.trivariate_unbounded_corr_component(log(v1_0*sf),log(v2_0*sf),rho=rho_seed)),
             paste0("scaled_",sf))
  }
  free <- .trivariate_unbounded_corr_optimize(free_starts,free_labels,free_nll,lower_free,upper_free,parscale_free,n_eff,maxit)

  SpF <- .trivariate_unbounded_corr_component(free$par[1],free$par[2],rho=free$par[3])
  SeF <- unpack_cov(free$par[3+seq_len(3L)],2L)
  dgF <- unbounded_reml_fullK_nll_from_covariances(x,SpF,SeF,TRUE)
  rho <- free$par[3]
  free_fit <- list(Sigma_P=SpF,Sigma_E=SeF,nll=dgF$nll,par=free$par,rho=rho,
                   fit_ok=is.finite(dgF$nll)&&dgF$min_total_factor>0,winner=free$winner,
                   min_total_factor=dgF$min_total_factor,optimizer_starts=free$starts)

  null <- .trivariate_unbounded_fit_interval_correlation_fixed_rho(x,1,start_fit=free_fit,maxit=maxit,label_prefix="null_r1")
  # Exact nesting safeguard: if fixed rho=1 numerically beats the nominal free
  # optimum, restart the free model from that boundary point and keep the better.
  if (is.finite(null$nll) && null$nll < dgF$nll-1e-6) {
    st <- c(null$par[1:2],1,unbounded_reml_pack_cov_exact(null$Sigma_E))
    retry <- .trivariate_unbounded_corr_optimize(list(st),"null_seed_exact_rho1",free_nll,lower_free,upper_free,parscale_free,n_eff,maxit)
    if (retry$nll < dgF$nll) {
      free <- retry
      SpF <- .trivariate_unbounded_corr_component(free$par[1],free$par[2],rho=free$par[3])
      SeF <- unpack_cov(free$par[3+seq_len(3L)],2L)
      dgF <- unbounded_reml_fullK_nll_from_covariances(x,SpF,SeF,TRUE)
      rho <- free$par[3]
      free_fit <- list(Sigma_P=SpF,Sigma_E=SeF,nll=dgF$nll,par=free$par,rho=rho,
                       fit_ok=is.finite(dgF$nll)&&dgF$min_total_factor>0,winner=free$winner,
                       min_total_factor=dgF$min_total_factor,optimizer_starts=free$starts)
      null <- .trivariate_unbounded_fit_interval_correlation_fixed_rho(x,1,start_fit=free_fit,maxit=maxit,label_prefix="null_r1")
    }
  }

  # ----------------------------------------------------------
  # Enforce exact nesting at the FINAL candidate level.
  #
  # The fixed-rho=1 model is a subset of the free model. Therefore:
  #
  #   NLL_free <= NLL_rho1
  #
  # must hold numerically.
  #
  # If the independently optimized rho=1 fit beats the nominal
  # unrestricted solution, then that null solution is itself a
  # perfectly valid unrestricted candidate. Promote it to the free
  # solution.
  #
  # Conversely, if the unrestricted optimum lies exactly at rho=1,
  # that unrestricted solution is itself a valid null candidate.
  # Use the same covariance solution for the null so the nested LRT
  # is exactly zero rather than being contaminated by independent
  # optimizer tolerances.
  # ----------------------------------------------------------

  boundary_tol_final <- 1e-8

  if (
    is.finite(null$nll) &&
    (
      !is.finite(dgF$nll) ||
      null$nll < dgF$nll
    )
  ) {

    # rho=1 null solution is a legal point in the unrestricted model.
    free$par <- c(
      null$par[1:2],
      1,
      null$par[3:5]
    )

    free$winner <- paste0(
      null$winner,
      "_promoted_to_free"
    )

    SpF <- null$Sigma_P
    SeF <- null$Sigma_E

    dgF <- unbounded_reml_fullK_nll_from_covariances(
      x,
      SpF,
      SeF,
      TRUE
    )

    rho <- 1

    free_fit <- list(
      Sigma_P=SpF,
      Sigma_E=SeF,
      nll=dgF$nll,
      par=free$par,
      rho=rho,
      fit_ok=
        is.finite(dgF$nll) &&
        dgF$min_total_factor>0,
      winner=free$winner,
      min_total_factor=
        dgF$min_total_factor,
      optimizer_starts=
        free$starts
    )
  }


  # If the unrestricted solution is at the rho=1 boundary, it is
  # itself a valid null solution.  Use it directly.  This makes the
  # nested models numerically identical at the boundary.
  if (
    is.finite(dgF$nll) &&
    abs(rho-1) <= boundary_tol_final
  ) {

    null <- list(
      Sigma_P=SpF,
      Sigma_E=SeF,
      nll=dgF$nll,

      # Fixed-rho parameterization omits rho itself:
      # [log(v1), log(v2), residual-Cholesky(3)]
      par=c(
        free$par[1:2],
        free$par[4:6]
      ),

      rho=1,
      fit_ok=
        is.finite(dgF$nll) &&
        dgF$min_total_factor>0,

      min_total_factor=
        dgF$min_total_factor,

      winner=paste0(
        free$winner,
        "_exact_boundary_null"
      ),

      optimizer_starts=
        null$optimizer_starts
    )
  }


  lrt_raw <- 2*(null$nll-dgF$nll)

  free_dominates_null <-
    is.finite(lrt_raw) &&
    lrt_raw >= -1e-8

  LRT <- if (free_dominates_null) {
    max(0,lrt_raw)
  } else {
    NA_real_
  }

  if (
    is.finite(LRT) &&
    abs(rho-1)<=boundary_tol_final &&
    LRT<=1e-6
  ) {
    LRT <- 0
  }

  # H0: rho=1 versus rho<1.
  # Boundary reference:
  #     0.5*chi0^2 + 0.5*chi1^2
  #
  # At LRT=0 the survival probability is exactly 1.
  p_boundary <- if (!is.finite(LRT)) {
    NA_real_
  } else if (LRT==0) {
    1
  } else {
    0.5*pchisq(
      LRT,
      df=1,
      lower.tail=FALSE
    )
  }

  # Conventional local Wald SE is retained only as a diagnostic for interior
  # estimates.  The profile-likelihood SE below is the primary uncertainty used
  # for cross-disease mean propagation.
  rho_se_wald <- ci_wald_lo <- ci_wald_hi <- NA_real_
  hessian_ok <- FALSE; hessian_condition <- NA_real_
  if (abs(rho)<1-1e-6) {
    H <- tryCatch(optimHess(free$par,free_nll),error=function(e)NULL)
    if (!is.null(H) && all(is.finite(H))) {
      invH <- tryCatch(.trivariate_unbounded_safe_information_inverse(H),error=function(e)NULL)
      if (!is.null(invH) && is.finite(invH$vcov[3,3]) && invH$vcov[3,3]>=0) {
        rho_se_wald <- sqrt(invH$vcov[3,3])
        ci_wald_lo <- max(-1,rho-1.96*rho_se_wald)
        ci_wald_hi <- min(1,rho+1.96*rho_se_wald)
        hessian_ok <- is.finite(rho_se_wald)
        hessian_condition <- invH$condition_number
      }
    }
  }

  corr0 <- list(input=x,free_fit=free_fit)
  prof <- if (isTRUE(profile)) {
    trivariate_unbounded_profile_interval_correlation(corr0,maxit=if(is.null(profile_maxit))max(500L,as.integer(maxit/2)) else as.integer(profile_maxit))
  } else NULL
  rho_se_profile <- if (!is.null(prof)) prof$r_profile_se else NA_real_
  ci_profile_lo <- if (!is.null(prof)) prof$r_profile_1se_low else NA_real_
  ci_profile_hi <- if (!is.null(prof)) prof$r_profile_1se_high else NA_real_

  free_fit_ok <- isTRUE(free_fit$fit_ok)&&is.finite(rho)&&abs(rho)<=1
  null_fit_ok <- isTRUE(null$fit_ok)
  test_ok <- free_fit_ok&&null_fit_ok&&free_dominates_null&&is.finite(p_boundary)

  summary <- data.frame(
    r_temporal=rho,
    # r_se is now the profile-likelihood one-sigma uncertainty scale.
    r_se=rho_se_profile,
    r_profile_se=rho_se_profile,
    r_profile_1se_low=ci_profile_lo,r_profile_1se_high=ci_profile_hi,
    r_profile_low_hit=if(!is.null(prof))prof$r_profile_low_hit else NA,
    r_profile_high_hit=if(!is.null(prof))prof$r_profile_high_hit else NA,
    r_profile_low_truncated=if(!is.null(prof))prof$r_profile_low_truncated else NA,
    r_profile_high_truncated=if(!is.null(prof))prof$r_profile_high_truncated else NA,
    r_profile_method=if(!is.null(prof))prof$r_profile_method else NA_character_,
    r_se_wald=rho_se_wald,r_wald_CI_low=ci_wald_lo,r_wald_CI_high=ci_wald_hi,
    rho_parameterization="direct_bounded",hessian_ok=hessian_ok,hessian_condition_number=hessian_condition,
    correlation_kernel_variance_0to5=SpF[1,1],
    correlation_kernel_variance_5to10=SpF[2,2],
    correlation_kernel_covariance=SpF[1,2],
    nll_r_free=dgF$nll,nll_r_equal_1=null$nll,
    LRT_r_equal_1=LRT,p_r_equal_1=p_boundary,r_equal_1_df=1L,
    r_equal_1_reference="0.5*chi0^2+0.5*chi1^2",
    r1_test_ok=test_ok,free_dominates_null=free_dominates_null,
    free_fit_ok=free_fit_ok,null_fit_ok=null_fit_ok,
    free_min_total_factor=dgF$min_total_factor,null_min_total_factor=null$min_total_factor,
    free_optimizer_winner=free$winner,null_optimizer_winner=null$winner,
    stringsAsFactors=FALSE
  )

  list(
    summary=summary,input=x,free_fit=free_fit,null_fit=null,
    profile=prof,LRT=LRT,p_boundary=p_boundary
  )
}

# ------------------------------------------------------------------
# Unconstrained trivariate temporal correlation for rP/rG
# ------------------------------------------------------------------
#
# Production temporal-correlation inference uses the SAME trivariate trivariate-unbounded
# likelihood as the interval-magnitude analysis.  For diseases with positive
# early and late kernel-component marginals,
#
#   r = Sigma_P[1,2] / sqrt(Sigma_P[1,1] * Sigma_P[2,2]).
#
# Sigma_P is not required to be PSD, so the finite-sample estimate is not
# clipped to [-1,1].  The population estimand remains a correlation.
#
# NUMERICAL DETAIL
# ----------------
# The saved broad-window trivariate-unbounded fit can originate from a validated diagnostic
# fit and therefore need not have been re-optimized under the exact production
# likelihood.  A freshly optimized r=1 null can then (incorrectly for a nested
# likelihood comparison) have a lower NLL than the saved unrestricted fit.
#
# To make the LRT numerically nested, we refine the unrestricted fit in an
# exactly equivalent parameterization with positive p11/p22:
#
#   p12 = sqrt(p11*p22) + delta12,
#
# where delta12 is unrestricted.  H0:r=1 is exactly delta12=0.  The free and
# null fits therefore use the same trivariate likelihood and nuisance
# parameterization, differ by one smooth parameter, and permit r on both sides
# of 1.  The ordinary chi-square(1) LRT then applies.  Any refined free fit is
# also used for interval PDV/H2 and the delta-method SE of r, so all quantities
# remain internally consistent.

.trivariate_unbounded_rpar_component3 <- function(par, r_equal_1=FALSE) {
  need <- if (isTRUE(r_equal_1)) 5L else 6L
  if (length(par) != need) stop("Wrong number of trivariate r parameters")
  v1 <- exp(par[1])
  v2 <- exp(par[2])
  root12 <- sqrt(v1*v2)
  if (isTRUE(r_equal_1)) {
    delta12 <- 0
    p13 <- par[3]; p23 <- par[4]; p33 <- par[5]
  } else {
    delta12 <- par[3]
    p13 <- par[4]; p23 <- par[5]; p33 <- par[6]
  }
  p12 <- root12 + delta12
  matrix(c(
    v1, p12, p13,
    p12, v2, p23,
    p13, p23, p33
  ),3,3,byrow=TRUE)
}

.trivariate_unbounded_rpar_pack_component <- function(Sp, r_equal_1=FALSE, tiny=1e-10) {
  Sp <- trivariate_unbounded_temporal_symm(Sp)
  p11 <- as.numeric(Sp[1,1]); p22 <- as.numeric(Sp[2,2])
  if (!is.finite(p11) || !is.finite(p22) || p11<=0 || p22<=0)
    stop("Temporal r parameterization requires positive early/late component marginals")
  base <- c(log(max(p11,tiny)), log(max(p22,tiny)))
  tail <- c(as.numeric(Sp[1,3]),as.numeric(Sp[2,3]),as.numeric(Sp[3,3]))
  if (isTRUE(r_equal_1)) return(c(base,tail))
  delta12 <- as.numeric(Sp[1,2]) - sqrt(p11*p22)
  c(base,delta12,tail)
}

.trivariate_unbounded_rpar_residual_bounds <- function(m=3L) {
  q <- m*(m+1L)/2L
  lo <- hi <- numeric(q)
  z <- 1L
  for (i in seq_len(m)) for (j in seq_len(i)) {
    if (i==j) { lo[z] <- -15; hi[z] <- 3 }
    else      { lo[z] <-  -5; hi[z] <- 5 }
    z <- z+1L
  }
  list(lower=lo,upper=hi)
}

.trivariate_unbounded_rpar_pack_residual <- function(Se) {
  tryCatch(
    unbounded_reml_pack_cov_exact(trivariate_unbounded_temporal_symm(Se)),
    error=function(e) unbounded_reml_pack_cov_exact(unbounded_reml_pd_floor(Se))
  )
}

# Multi-start optimizer for the unrestricted temporal-r parameterization or
# its exactly nested r=1 submodel.  Initial points are retained as candidates,
# so when an r=1 fit is supplied as an extra free-model start the resulting
# unrestricted NLL is guaranteed (up to floating-point tolerance) not to be
# worse than that null NLL.
# Analytic gradient of the spectral Gaussian likelihood. No finite differences
# across the positive-definite feasibility boundary are used in optimization.
.trivariate_unbounded_rpar_gradient <- function(input, par, r_equal_1=FALSE) {
 nP<-if(r_equal_1)5L else 6L
 P<-.trivariate_unbounded_rpar_component3(par[seq_len(nP)],r_equal_1)
 E<-unpack_cov(par[nP+seq_len(6L)],3L)
 R<-chol(E);W<-forwardsolve(t(R),diag(3));eg<-eigen(trivariate_unbounded_temporal_symm(W%*%P%*%t(W)),symmetric=TRUE)
 T<-t(W)%*%eg$vectors;sc<-1+outer(input$lambda,eg$values)
 if(any(sc<=1e-10)||any(!is.finite(sc)))stop('Gradient outside feasible covariance domain')
 V<-((input$Z%*%T)/sc)%*%t(T)
 Ei<-chol2inv(R)
 GP<-.5*(T%*%diag(colSums(sc^-1*input$lambda),3)%*%t(T)-crossprod(V*sqrt(input$lambda)))
 GE<-.5*(T%*%diag(colSums(sc^-1),3)%*%t(T)-crossprod(V)+input$n_perp*Ei-Ei%*%input$Yperp%*%Ei)
 root<-sqrt(P[1,1]*P[2,2]);gp<-c(GP[1,1]*P[1,1]+GP[1,2]*root,GP[2,2]*P[2,2]+GP[1,2]*root)
 if(!r_equal_1)gp<-c(gp,2*GP[1,2])
 gp<-c(gp,2*GP[1,3],2*GP[2,3],GP[3,3])
 LL<-t(R);GL<-2*GE%*%LL;ge<-numeric(6);k<-1L
 for(i in 1:3)for(j in seq_len(i)){ge[k]<-GL[i,j]*if(i==j)LL[i,j] else 1;k<-k+1L}
 c(gp,ge)
}

# Feasible Armijo BFGS polish. A failed line search never implies convergence.
.trivariate_unbounded_feasible_polish <- function(q, fn, gr, lower, upper, maxit, tol=1e-7) {
 H<-diag(length(q));v<-fn(q);g<-gr(q);conv<-1L
 for(it in seq_len(maxit)){
  if(max(abs(g))<tol){conv<-0L;break}
  step<- -as.numeric(H%*%g)
  if(sum(step*g)>=0||any(!is.finite(step))){H<-diag(length(q));step<- -g}
  alpha<-min(1,10/max(10,max(abs(step))));accepted<-FALSE
  for(j in 1:60){qn<-pmin(pmax(q+alpha*step,lower),upper);s<-qn-q;vn<-fn(qn)
   if(sum(g*s)<0 && is.finite(vn)&&vn<=v+1e-4*sum(g*s)){accepted<-TRUE;break};alpha<-alpha/2
  }
  if(!accepted)break
  gn<-gr(qn);y<-gn-g;sy<-sum(s*y)
  if(sy>1e-12*sqrt(sum(s*s)*sum(y*y))){rho<-1/sy;A<-diag(length(q))-rho*tcrossprod(s,y);H<-A%*%H%*%t(A)+rho*tcrossprod(s)}else H<-diag(length(q))
  q<-qn;v<-vn;g<-gn
 }
 list(par=q,value=v,convergence=if(max(abs(g))<tol)0L else conv,iterations=it,gradient_max=max(abs(g)))
}

.trivariate_unbounded_fit_trivariate_r_parameterization <- function(input, start_fit,
                                                        r_equal_1=FALSE,
                                                        extra_fits=list(),
                                                        maxit=2000L,
                                                        label_prefix=NULL) {
  trivariate_unbounded_temporal_require(input)
  if (!isTRUE(r_equal_1)) trivariate_unbounded_temporal_require(input,start_fit)
  if (is.null(start_fit$Sigma_P) || is.null(start_fit$Sigma_E) ||
      !all(dim(as.matrix(start_fit$Sigma_P))==c(3L,3L)) ||
      !all(dim(as.matrix(start_fit$Sigma_E))==c(3L,3L)) ||
      any(!is.finite(as.matrix(start_fit$Sigma_P))) ||
      any(!is.finite(as.matrix(start_fit$Sigma_E))))
    stop("Temporal-r optimizer start must contain finite 3x3 Sigma_P and Sigma_E matrices")
  Z <- as.matrix(input$Z)
  Yperp <- trivariate_unbounded_temporal_symm(input$Yperp)
  n_eff <- length(input$lambda)+input$n_perp
  kt <- sum(as.numeric(input$lambda))/n_eff
  S0 <- trivariate_unbounded_temporal_symm((crossprod(Z)+Yperp)/n_eff)
  Sp0 <- trivariate_unbounded_temporal_symm(start_fit$Sigma_P)
  Se0 <- trivariate_unbounded_temporal_symm(start_fit$Sigma_E)
  tiny <- max(1e-12,1e-8*max(diag(S0)))

  extra_abs <- 0
  if (length(extra_fits)) {
    extra_abs <- max(vapply(extra_fits,function(z) {
      if (is.null(z$Sigma_P)) return(0)
      max(abs(as.matrix(z$Sigma_P)),na.rm=TRUE)
    },numeric(1)),0,na.rm=TRUE)
  }
  pbound <- max(1,20*max(abs(S0),abs(Sp0),extra_abs,na.rm=TRUE))
  log_upper <- log(max(pbound,exp(3)))
  cov_scale <- max(max(abs(S0)),1e-3)

  nP <- if (isTRUE(r_equal_1)) 5L else 6L
  if (isTRUE(r_equal_1)) {
    lowerP <- c(-25,-25,rep(-pbound,3))
    upperP <- c(log_upper,log_upper,rep(pbound,3))
    pscaleP <- c(1,1,rep(cov_scale,3))
  } else {
    lowerP <- c(-25,-25,rep(-pbound,4))
    upperP <- c(log_upper,log_upper,rep(pbound,4))
    pscaleP <- c(1,1,rep(cov_scale,4))
  }
  eb <- .trivariate_unbounded_rpar_residual_bounds(3L)
  lower <- c(lowerP,eb$lower)
  upper <- c(upperP,eb$upper)

  pscaleE <- numeric(6L)
  z <- 1L
  for (i in 1:3) for (j in seq_len(i)) {
    pscaleE[z] <- if (i==j) 1 else sqrt(max(S0[i,i],1e-8))
    z <- z+1L
  }
  parscale <- c(pscaleP,pscaleE)

  nll <- function(par) {
    Sp <- .trivariate_unbounded_rpar_component3(par[seq_len(nP)],r_equal_1=r_equal_1)
    Se <- unpack_cov(par[nP+seq_len(6L)],3L)
    v <- unbounded_reml_fullK_nll_from_covariances(input,Sp,Se)
    if (is.finite(v)) v else 1e100
  }

  starts <- list(); labels <- character()
  add_start_matrices <- function(Sp,Se,label) {
    Sp <- trivariate_unbounded_temporal_symm(Sp)
    if (!all(is.finite(c(Sp[1,1],Sp[2,2]))) || Sp[1,1]<=0 || Sp[2,2]<=0)
      return(invisible(FALSE))
    pp <- tryCatch(.trivariate_unbounded_rpar_pack_component(Sp,r_equal_1=r_equal_1,tiny=tiny),error=function(e)NULL)
    ee <- tryCatch(.trivariate_unbounded_rpar_pack_residual(Se),error=function(e)NULL)
    if (is.null(pp) || is.null(ee)) return(invisible(FALSE))
    st <- c(pp,ee)
    # Dynamic bounds are deliberately constructed from all supplied starts.
    # Clipping is retained as a final numerical guard only.
    st2 <- pmin(pmax(st,lower),upper)
    vv <- nll(st2)
    if (is.finite(vv) && vv<1e99) {
      starts[[length(starts)+1L]] <<- st2
      labels <<- c(labels,label)
      return(invisible(TRUE))
    }
    invisible(FALSE)
  }
  add_start_fit <- function(ff,label,add_moment=TRUE) {
    if (is.null(ff) || is.null(ff$Sigma_P) || is.null(ff$Sigma_E)) return(invisible(FALSE))
    Sp <- trivariate_unbounded_temporal_symm(ff$Sigma_P)
    Se <- trivariate_unbounded_temporal_symm(ff$Sigma_E)
    ok <- add_start_matrices(Sp,Se,paste0(label,"_exact"))
    if (isTRUE(add_moment) && is.finite(Sp[1,1]) && is.finite(Sp[2,2]) && Sp[1,1]>0 && Sp[2,2]>0) {
      Sp_use <- if (isTRUE(r_equal_1)) {
        zz <- Sp; zz[1,2] <- zz[2,1] <- sqrt(zz[1,1]*zz[2,2]); zz
      } else Sp
      add_start_matrices(Sp_use,unbounded_reml_pd_floor(S0-kt*Sp_use),paste0(label,"_moment"))
    }
    invisible(ok)
  }

  # For the r=1 null, also construct starts that stay close to the
  # unrestricted fit in TOTAL covariance.  After projecting only p12 onto
  # r=1, choose residual covariances
  #
  #   Sigma_E,new = Sigma_E,free + lambda_ref * (Sigma_P,free-Sigma_P,r1),
  #
  # so the total covariance is exactly preserved at lambda_ref.  These starts
  # are complementary to the guaranteed-safe PSD starts below: analytic
  # gradients improve local optimization, while compensated starts make it
  # much less likely that the null optimizer begins in a distant likelihood
  # basin.  Every candidate is still filtered through the exact likelihood,
  # so no infeasible covariance is ever accepted.
  if (isTRUE(r_equal_1) && Sp0[1,1]>0 && Sp0[2,2]>0) {
    Sp_comp <- Sp0
    Sp_comp[1,2] <- Sp_comp[2,1] <- sqrt(Sp0[1,1]*Sp0[2,2])
    lam <- as.numeric(input$lambda)
    lam_refs <- unique(c(
      0, kt, mean(lam), median(lam),
      as.numeric(quantile(lam,c(.10,.25,.75,.90),names=FALSE,type=7))
    ))
    lam_refs <- lam_refs[is.finite(lam_refs) & lam_refs>=0]
    for (lr in lam_refs) {
      Se_comp <- Se0 + lr*(Sp0-Sp_comp)
      add_start_matrices(
        Sp_comp,Se_comp,
        paste0("r1_compensated_lambda_",format(lr,digits=7,trim=TRUE,scientific=TRUE))
      )
    }
  }

  # The r=1 null needs at least one guaranteed interior likelihood point.
  # Projecting the empirical free component onto r=1 can be infeasible when
  # that component is large or strongly coupled to C0: the resulting total
  # covariance Sigma_E + lambda*Sigma_P may cease to be positive definite for
  # some kernel eigenvalues before optim() is ever called.  Build additional
  # interval-only PSD starts whose residual covariance carries the empirical
  # trait covariance.  Because lambda>=0 for a kernel eigenspectrum, a PD
  # residual plus this PSD protein component is a valid total covariance for
  # every eigenvalue.  These starts therefore make the null surface reachable
  # even when all projected empirical starts are invalid.
  if (isTRUE(r_equal_1)) {
    v1_ref <- max(as.numeric(Sp0[1,1]), tiny*100)
    v2_ref <- max(as.numeric(Sp0[2,2]), tiny*100)
    for (sf_safe in c(1e-4,1e-3,1e-2,.05,.25,1)) {
      v1_safe <- max(v1_ref*sf_safe,tiny*100)
      v2_safe <- max(v2_ref*sf_safe,tiny*100)
      Sp_safe <- matrix(0,3,3)
      Sp_safe[1,1] <- v1_safe
      Sp_safe[2,2] <- v2_safe
      Sp_safe[1,2] <- Sp_safe[2,1] <- sqrt(v1_safe*v2_safe)
      add_start_matrices(
        Sp_safe,unbounded_reml_pd_floor(S0),
        paste0("safe_interval_only_",format(sf_safe,scientific=FALSE,trim=TRUE),"_empirical_residual")
      )
      add_start_matrices(
        Sp_safe,unbounded_reml_pd_floor(S0-kt*Sp_safe),
        paste0("safe_interval_only_",format(sf_safe,scientific=FALSE,trim=TRUE),"_moment_residual")
      )
    }

    # Bridge from the guaranteed interval-only start toward the nuisance
    # structure of the projected unrestricted fit.  Invalid bridge points are
    # simply discarded by add_start_matrices(); small-alpha points are useful
    # for difficult diseases where the optimizer otherwise cannot enter the
    # empirically relevant part of the r=1 surface.
    if (Sp0[1,1]>0 && Sp0[2,2]>0) {
      for (aa in c(.02,.05,.10,.25,.50,.75)) {
        Sp_bridge <- matrix(0,3,3)
        Sp_bridge[1,1] <- Sp0[1,1]
        Sp_bridge[2,2] <- Sp0[2,2]
        Sp_bridge[1,2] <- Sp_bridge[2,1] <- sqrt(Sp0[1,1]*Sp0[2,2])
        Sp_bridge[1,3] <- Sp_bridge[3,1] <- aa*Sp0[1,3]
        Sp_bridge[2,3] <- Sp_bridge[3,2] <- aa*Sp0[2,3]
        Sp_bridge[3,3] <- aa*Sp0[3,3]
        add_start_matrices(
          Sp_bridge,unbounded_reml_pd_floor(S0),
          paste0("r1_bridge_",format(aa,trim=TRUE),"_empirical_residual")
        )
        add_start_matrices(
          Sp_bridge,unbounded_reml_pd_floor(S0-kt*Sp_bridge),
          paste0("r1_bridge_",format(aa,trim=TRUE),"_moment_residual")
        )
      }
    }
  }

  # Exact current fit is always a free-model candidate.  Under the null it is
  # projected only in p12; all C0 nuisance covariances remain unchanged.
  if (isTRUE(r_equal_1)) {
    Sp_proj <- Sp0
    if (Sp_proj[1,1]>0 && Sp_proj[2,2]>0)
      Sp_proj[1,2] <- Sp_proj[2,1] <- sqrt(Sp_proj[1,1]*Sp_proj[2,2])
    add_start_matrices(Sp_proj,Se0,"current_projected_r1_exact")
    add_start_matrices(Sp_proj,unbounded_reml_pd_floor(S0-kt*Sp_proj),"current_projected_r1_moment")
  } else {
    add_start_fit(start_fit,"current",add_moment=TRUE)
    # Also explore the r=1 surface from the same nuisance values.
    if (Sp0[1,1]>0 && Sp0[2,2]>0) {
      Sp_r1 <- Sp0
      Sp_r1[1,2] <- Sp_r1[2,1] <- sqrt(Sp_r1[1,1]*Sp_r1[2,2])
      add_start_matrices(Sp_r1,Se0,"current_r1_projection_exact")
      add_start_matrices(Sp_r1,unbounded_reml_pd_floor(S0-kt*Sp_r1),"current_r1_projection_moment")
    }
  }

  for (kk in seq_along(extra_fits)) add_start_fit(extra_fits[[kk]],paste0("extra_",kk),add_moment=TRUE)

  # Scale interval component magnitudes around the current solution.  For the
  # free model retain the current raw p12 departure from r=1; for the null the
  # departure is identically zero.
  if (Sp0[1,1]>0 && Sp0[2,2]>0) {
    delta0 <- Sp0[1,2]-sqrt(Sp0[1,1]*Sp0[2,2])
    for (sf in c(.25,.5,.8,1.25,2,4)) {
      Sp <- Sp0
      Sp[1,1] <- Sp0[1,1]*sf
      Sp[2,2] <- Sp0[2,2]*sf
      if (isTRUE(r_equal_1)) {
        Sp[1,2] <- Sp[2,1] <- sqrt(Sp[1,1]*Sp[2,2])
      } else {
        Sp[1,2] <- Sp[2,1] <- sqrt(Sp[1,1]*Sp[2,2]) + delta0
      }
      add_start_matrices(Sp,Se0,paste0("scaled_",sf,"_exact"))
      add_start_matrices(Sp,unbounded_reml_pd_floor(S0-kt*Sp),paste0("scaled_",sf,"_moment"))
    }
  }

  if (!length(starts)) stop("No valid trivariate temporal-r optimizer starts")
  keys <- vapply(starts,function(p)paste(signif(p,12),collapse="|"),character(1))
  keep <- !duplicated(keys); starts <- starts[keep]; labels <- labels[keep]
  initial_nll <- vapply(starts,nll,numeric(1))

  fnq <- function(q){v<-nll(q*parscale);if(v>=1e99)Inf else v/n_eff}
  grq <- function(q).trivariate_unbounded_rpar_gradient(input,q*parscale,r_equal_1)*parscale/n_eff
  fits <- lapply(starts,function(st)tryCatch({
    q0<-st/parscale
    f<-tryCatch(nlminb(q0,objective=fnq,gradient=grq,lower=lower/parscale,upper=upper/parscale,
      control=list(iter.max=maxit,eval.max=maxit*4L,rel.tol=1e-12,x.tol=1e-10)),
      error=function(e)list(par=q0,objective=fnq(q0)))
    q<-if(is.finite(f$objective)&&f$objective<=fnq(q0))f$par else q0
    polished<-.trivariate_unbounded_feasible_polish(q,fnq,grq,lower/parscale,upper/parscale,maxit)
    polished$par<-polished$par*parscale
    polished
  },error=function(e)e))
  optimized_nll <- vapply(fits,function(f)if(inherits(f,"error"))Inf else nll(f$par),numeric(1))

  candidate_par <- starts
  candidate_nll <- initial_nll
  candidate_label <- paste0(labels,"_initial")
  candidate_conv <- rep(NA_integer_,length(starts))
  candidate_grad <- rep(NA_real_,length(starts))
  candidate_optimized <- rep(FALSE,length(starts))
  for (i in seq_along(fits)) if (!inherits(fits[[i]],"error") && is.finite(optimized_nll[i])) {
    candidate_par[[length(candidate_par)+1L]] <- fits[[i]]$par
    candidate_nll <- c(candidate_nll,optimized_nll[i])
    candidate_label <- c(candidate_label,paste0(labels[i],"_optim"))
    candidate_conv <- c(candidate_conv,as.integer(fits[[i]]$convergence))
    candidate_grad <- c(candidate_grad,as.numeric(fits[[i]]$gradient_max))
    candidate_optimized <- c(candidate_optimized,TRUE)
  }
  good <- is.finite(candidate_nll)&candidate_nll<1e99
  if (!any(good)) stop("All trivariate temporal-r optimizer candidates failed")
  stationary <- good & candidate_optimized & !is.na(candidate_conv) & candidate_conv==0L &
    is.finite(candidate_grad) & candidate_grad<1e-7
  # A non-stationary point at the feasibility wall must never displace a
  # validated stationary solution merely because its NLL is numerically lower.
  # If no stationary candidate exists, retain the best point only for
  # diagnostics and mark the fit non-converged below.
  pool <- if (any(stationary)) which(stationary) else which(good)
  idx <- pool[which.min(candidate_nll[pool])]
  best_any_idx <- which(good)[which.min(candidate_nll[good])]
  best_any_nll <- candidate_nll[best_any_idx]
  best_stationary_nll <- if(any(stationary)) min(candidate_nll[stationary]) else NA_real_

  # Preserve the actual best candidate, not only its likelihood.  A lower-NLL
  # non-stationary point at the covariance-feasibility wall is diagnostically
  # valuable: the endpoint chart can use its total covariance as an exact
  # feasible start and determine whether the apparent boundary solution is
  # merely a coordinate/initialization artifact or a genuine non-regular
  # likelihood direction.
  best_any_par <- candidate_par[[best_any_idx]]
  best_any_Sp <- .trivariate_unbounded_rpar_component3(best_any_par[seq_len(nP)],r_equal_1=r_equal_1)
  best_any_Se <- unpack_cov(best_any_par[nP+seq_len(6L)],3L)

  par <- candidate_par[[idx]]
  Sp <- .trivariate_unbounded_rpar_component3(par[seq_len(nP)],r_equal_1=r_equal_1)
  Se <- unpack_cov(par[nP+seq_len(6L)],3L)
  dg <- unbounded_reml_fullK_nll_from_covariances(input,Sp,Se,TRUE)
  optimized_winner <- isTRUE(candidate_optimized[idx])
  conv_winner <- candidate_conv[idx]

  out <- start_fit
  out$Sigma_P <- Sp
  out$Sigma_E <- Se
  out$nll <- dg$nll
  out$par <- par
  out$n_traits <- 3L
  out$fit_ok <- is.finite(dg$nll) && dg$min_total_factor>1e-10
  out$gradient_max <- max(abs(grq(par/parscale)))
  out$optimizer_converged <- optimized_winner && isTRUE(conv_winner==0L) && is.finite(out$gradient_max) && out$gradient_max<1e-7
  out$optimizer_version <- "analytic_feasible_v5"
  out$winner_is_optimized <- optimized_winner
  out$convergence <- conv_winner
  out$optimizer_winner <- candidate_label[idx]
  out$covariance_parameterization <- if (isTRUE(r_equal_1))
    "trivariate_r1_nested__residual_cholesky" else
    "trivariate_unconstrained_r_delta12__residual_cholesky"
  out$min_total_factor <- dg$min_total_factor
  out$min_eig_component <- dg$min_eig_component
  out$min_eig_residual <- dg$min_eig_residual
  out$r_equal_1_fixed <- isTRUE(r_equal_1)
  out$optimizer_starts <- data.frame(
    start=seq_along(starts),label=labels,initial_nll=initial_nll,
    gradient_max=vapply(fits,function(f)if(inherits(f,"error"))NA_real_ else f$gradient_max,numeric(1)),
    error=vapply(fits,function(f)if(inherits(f,"error"))conditionMessage(f) else "",character(1)),
    optimized_nll=ifelse(is.finite(optimized_nll),optimized_nll,NA_real_),
    convergence=vapply(fits,function(f)if(inherits(f,"error"))999L else as.integer(f$convergence),integer(1)),
    stringsAsFactors=FALSE
  )
  out$optimizer_n_starts <- length(starts)
  out$best_any_nll <- best_any_nll
  out$best_stationary_nll <- best_stationary_nll
  out$best_any_candidate <- list(
    Sigma_P=trivariate_unbounded_temporal_symm(best_any_Sp),
    Sigma_E=trivariate_unbounded_temporal_symm(best_any_Se),
    nll=as.numeric(best_any_nll),
    optimizer_winner=as.character(candidate_label[best_any_idx]),
    optimizer_converged=isTRUE(stationary[best_any_idx]),
    fit_ok=is.finite(best_any_nll)
  )
  out$nonstationary_nll_advantage <- if(is.finite(best_stationary_nll))
    best_stationary_nll-best_any_nll else NA_real_
  out$r1_compensated_start_count <- if (isTRUE(r_equal_1))
    sum(grepl("^r1_compensated_lambda_",labels)) else 0L
  if (isTRUE(r_equal_1)) out$r_null <- 1
  out
}


# ------------------------------------------------------------------
# Extended-domain likelihood used ONLY by temporal-r endpoint diagnostics
# ------------------------------------------------------------------
# The production trivariate-unbounded likelihood intentionally rejects generalized total-
# covariance factors <=1e-10.  That is a sensible generic safety guard, but it
# is too coarse for deciding whether an apparent temporal-r optimum is truly at
# a covariance boundary or merely lies just beyond that computational cutoff.
# The endpoint chart has positive-definite endpoint covariances by construction,
# so for this diagnostic/refinement path we can safely evaluate a smaller
# strictly-positive factor range without changing any other analysis.
.trivariate_unbounded_temporal_r_factor_floor <- function() 1e-14

.trivariate_unbounded_temporal_r_nll_from_covariances <- function(input, Sigma_P, Sigma_E,
                                                      return_diagnostics=FALSE,
                                                      factor_floor=.trivariate_unbounded_temporal_r_factor_floor()) {
  unbounded_reml_validate_fullK_input(input)
  Z <- as.matrix(input$Z)
  Yperp <- trivariate_unbounded_temporal_symm(input$Yperp)
  lambda <- as.numeric(input$lambda)
  n_perp <- as.integer(input$n_perp)
  m <- ncol(Z); r <- length(lambda); n_eff <- r+n_perp
  P <- trivariate_unbounded_temporal_symm(Sigma_P)
  E <- trivariate_unbounded_temporal_symm(Sigma_E)
  Re <- tryCatch(chol(E),error=function(e)NULL)
  if(is.null(Re)) {
    if(return_diagnostics)return(list(nll=Inf,min_total_factor=-Inf,
      min_eig_component=min(eigen(P,symmetric=TRUE,only.values=TRUE)$values),
      min_eig_residual=NA_real_,factor_floor=factor_floor))
    return(Inf)
  }
  W0 <- forwardsolve(t(Re),diag(m))
  B <- trivariate_unbounded_temporal_symm(W0%*%P%*%t(W0))
  ee <- tryCatch(eigen(B,symmetric=TRUE),error=function(e)NULL)
  if(is.null(ee)||any(!is.finite(ee$values))) {
    if(return_diagnostics)return(list(nll=Inf,min_total_factor=-Inf,
      min_eig_component=NA_real_,min_eig_residual=min(eigen(E,symmetric=TRUE,only.values=TRUE)$values),
      factor_floor=factor_floor))
    return(Inf)
  }
  d <- as.numeric(ee$values)
  scales <- 1+outer(lambda,d)
  mtf <- min(scales)
  if(any(!is.finite(scales)) || mtf <= factor_floor) {
    if(return_diagnostics)return(list(nll=Inf,min_total_factor=mtf,
      min_eig_component=min(eigen(P,symmetric=TRUE,only.values=TRUE)$values),
      min_eig_residual=min(eigen(E,symmetric=TRUE,only.values=TRUE)$values),factor_floor=factor_floor))
    return(Inf)
  }
  T0 <- t(W0)%*%ee$vectors
  Zt <- Z%*%T0
  logdet_spec <- r*2*sum(log(diag(Re))) + sum(log(scales))
  quad_spec <- sum(Zt^2/scales)
  Sei <- chol2inv(Re)
  value <- .5*(logdet_spec+quad_spec+n_perp*2*sum(log(diag(Re)))+
                sum(Yperp*t(Sei))+n_eff*m*log(2*pi))
  if(!is.finite(value))value<-Inf
  if(!return_diagnostics)return(value)
  list(nll=value,min_total_factor=mtf,
       min_eig_component=min(eigen(P,symmetric=TRUE,only.values=TRUE)$values),
       min_eig_residual=min(eigen(E,symmetric=TRUE,only.values=TRUE)$values),
       factor_floor=factor_floor)
}

# ------------------------------------------------------------------
# Smooth endpoint chart for the UNRESTRICTED trivariate model
# ------------------------------------------------------------------
# For a PSD kernel eigenspectrum lambda in [0,lambda_max],
#
#   V(lambda) = Sigma_E + lambda Sigma_P
#
# is positive definite for every observed lambda whenever both endpoints
# Sigma_E and V(lambda_max) are positive definite, because the PD cone is
# convex and V(lambda) is their affine interpolation.  Parameterizing these
# two endpoint covariances by Cholesky factors therefore removes the hard
# positive-definiteness wall from the free-model optimizer while leaving the
# likelihood and the arbitrary symmetric Sigma_P model unchanged:
#
#   Sigma_P = {V(lambda_max)-Sigma_E}/lambda_max.
#
# This chart is used only to refine the unrestricted fit.  The r=1 null keeps
# the normalized delta12 parameterization above because it imposes the null
# exactly and has behaved well empirically.
.trivariate_unbounded_chol_gradient <- function(G, packed, m=3L) {
  L <- matrix(0,m,m); z <- 1L
  for(i in seq_len(m)) for(j in seq_len(i)) {
    L[i,j] <- if(i==j) exp(packed[z]) else packed[z]
    z <- z+1L
  }
  GL <- 2*trivariate_unbounded_temporal_symm(G)%*%L
  out <- numeric(m*(m+1L)/2L); z <- 1L
  for(i in seq_len(m)) for(j in seq_len(i)) {
    out[z] <- GL[i,j]*if(i==j)L[i,j] else 1
    z <- z+1L
  }
  out
}

.trivariate_unbounded_raw_cov_gradients <- function(input, Sigma_P, Sigma_E) {
  P <- trivariate_unbounded_temporal_symm(Sigma_P)
  E <- trivariate_unbounded_temporal_symm(Sigma_E)
  R <- chol(E)
  W <- forwardsolve(t(R),diag(3))
  eg <- eigen(trivariate_unbounded_temporal_symm(W%*%P%*%t(W)),symmetric=TRUE)
  T <- t(W)%*%eg$vectors
  sc <- 1+outer(input$lambda,eg$values)
  if(any(sc<=.trivariate_unbounded_temporal_r_factor_floor())||any(!is.finite(sc)))
    stop("Raw gradient outside feasible covariance domain")
  V <- ((input$Z%*%T)/sc)%*%t(T)
  Ei <- chol2inv(R)
  GP <- .5*(T%*%diag(colSums(sc^-1*input$lambda),3)%*%t(T)-
              crossprod(V*sqrt(input$lambda)))
  GE <- .5*(T%*%diag(colSums(sc^-1),3)%*%t(T)-crossprod(V)+
              input$n_perp*Ei-Ei%*%input$Yperp%*%Ei)
  list(GP=trivariate_unbounded_temporal_symm(GP),GE=trivariate_unbounded_temporal_symm(GE))
}

# Keep the production normalized-r gradient algebra in one place.  The sign
# convention here is derivative of NLL, matching nlminb/objective.
.trivariate_unbounded_rpar_gradient <- function(input, par, r_equal_1=FALSE) {
 nP<-if(r_equal_1)5L else 6L
 P<-.trivariate_unbounded_rpar_component3(par[seq_len(nP)],r_equal_1)
 E<-unpack_cov(par[nP+seq_len(6L)],3L)
 gg<-.trivariate_unbounded_raw_cov_gradients(input,P,E); GP<-gg$GP; GE<-gg$GE
 root<-sqrt(P[1,1]*P[2,2]);gp<-c(GP[1,1]*P[1,1]+GP[1,2]*root,GP[2,2]*P[2,2]+GP[1,2]*root)
 if(!r_equal_1)gp<-c(gp,2*GP[1,2])
 gp<-c(gp,2*GP[1,3],2*GP[2,3],GP[3,3])
 ge<-.trivariate_unbounded_chol_gradient(GE,par[nP+seq_len(6L)],3L)
 c(gp,ge)
}

.trivariate_unbounded_endpoint_unpack <- function(par, lambda_max) {
  Se <- unpack_cov(par[1:6],3L)
  Smax <- unpack_cov(par[7:12],3L)
  list(Sigma_E=Se,Sigma_max=Smax,
       Sigma_P=trivariate_unbounded_temporal_symm((Smax-Se)/lambda_max))
}

.trivariate_unbounded_endpoint_gradient <- function(input, par, lambda_max) {
  zz <- .trivariate_unbounded_endpoint_unpack(par,lambda_max)
  gg <- .trivariate_unbounded_raw_cov_gradients(input,zz$Sigma_P,zz$Sigma_E)
  # P=(Smax-E)/lambda_max, hence dL/dSmax=GP/lambda_max and
  # dL/dE (in this chart)=GE-GP/lambda_max.
  gE <- gg$GE-gg$GP/lambda_max
  gM <- gg$GP/lambda_max
  c(.trivariate_unbounded_chol_gradient(gE,par[1:6],3L),
    .trivariate_unbounded_chol_gradient(gM,par[7:12],3L))
}

.trivariate_unbounded_fit_trivariate_free_endpoint <- function(input,start_fit,
                                                   extra_fits=list(),
                                                   maxit=2000L) {
  trivariate_unbounded_temporal_require(input,start_fit)
  lam <- as.numeric(input$lambda)
  if(any(!is.finite(lam)) || length(lam)==0L || min(lam) < -1e-12)
    stop("Endpoint chart requires a finite non-negative kernel eigenspectrum")
  lambda_max <- max(lam)
  if(!is.finite(lambda_max)||lambda_max<=0)stop("Endpoint chart requires lambda_max>0")
  n_eff <- length(lam)+input$n_perp
  eb <- .trivariate_unbounded_rpar_residual_bounds(3L)
  # Permit a wider lower log-Cholesky range than the normalized chart.  This
  # is for diagnosis, not acceptance: a solution that collapses an endpoint
  # covariance is rejected by the explicit interior regularity check below.
  lower <- c(rep(c(-32,-5,-32,-5,-5,-32),2L))
  upper <- c(rep(c(5,5,5,5,5,5),2L))

  starts <- list(); labels <- character()
  add_fit <- function(ff,label) {
    if(is.null(ff)||is.null(ff$Sigma_P)||is.null(ff$Sigma_E))return(invisible(FALSE))
    Se <- trivariate_unbounded_temporal_symm(ff$Sigma_E)
    Sm <- trivariate_unbounded_temporal_symm(Se+lambda_max*trivariate_unbounded_temporal_symm(ff$Sigma_P))
    ep <- tryCatch(unbounded_reml_pack_cov_exact(Se),error=function(e)NULL)
    mp <- tryCatch(unbounded_reml_pack_cov_exact(Sm),error=function(e)NULL)
    if(is.null(ep)||is.null(mp))return(invisible(FALSE))
    st <- c(ep,mp)
    if(any(!is.finite(st)))return(invisible(FALSE))
    lab <- if(!is.null(ff$endpoint_seed_label) && nzchar(as.character(ff$endpoint_seed_label)[1]))
      as.character(ff$endpoint_seed_label)[1] else label
    starts[[length(starts)+1L]] <<- st
    labels <<- c(labels,lab)
    invisible(TRUE)
  }
  add_fit(start_fit,"saved_exact")
  for(k in seq_along(extra_fits))add_fit(extra_fits[[k]],paste0("extra_",k,"_exact"))

  # Add smooth perturbations of Sigma_P while retaining exact endpoint
  # feasibility.  Invalid endpoint matrices are simply skipped.
  Sp0 <- trivariate_unbounded_temporal_symm(start_fit$Sigma_P)
  Se0 <- trivariate_unbounded_temporal_symm(start_fit$Sigma_E)
  for(sf in c(.5,.8,1,1.25,2)) {
    ff <- start_fit; ff$Sigma_P <- sf*Sp0; ff$Sigma_E <- Se0
    add_fit(ff,paste0("scaledP_",sf))
  }
  if(!length(starts))stop("No valid endpoint-chart unrestricted starts")
  keys <- vapply(starts,function(p)paste(signif(p,12),collapse="|"),character(1))
  keep <- !duplicated(keys); starts<-starts[keep]; labels<-labels[keep]

  # The exact boundary handoff must not be silently discarded by generic
  # Cholesky bounds. Widen each coordinate just enough to contain every exact
  # supplied start, with a modest margin for local optimization.
  SM <- do.call(rbind,starts)
  lo_start <- apply(SM,2,min); hi_start <- apply(SM,2,max)
  margin <- pmax(.5,.1*pmax(abs(lo_start),abs(hi_start),1))
  lower <- pmin(lower,lo_start-margin)
  upper <- pmax(upper,hi_start+margin)

  unpack_nll <- function(par) {
    zz <- .trivariate_unbounded_endpoint_unpack(par,lambda_max)
    .trivariate_unbounded_temporal_r_nll_from_covariances(input,zz$Sigma_P,zz$Sigma_E)
  }
  # Scale Cholesky off-diagonals to the empirical SD scale.  Log diagonals are
  # already dimensionless.
  S0 <- trivariate_unbounded_temporal_symm((crossprod(input$Z)+input$Yperp)/n_eff)
  sd0 <- sqrt(pmax(diag(S0),1e-8))
  ps6 <- c(1,sd0[2],1,sd0[3],sd0[3],1)
  parscale <- c(ps6,ps6)
  fnq <- function(q){v<-unpack_nll(q*parscale);if(is.finite(v))v/n_eff else Inf}
  grq <- function(q).trivariate_unbounded_endpoint_gradient(input,q*parscale,lambda_max)*parscale/n_eff

  fits <- lapply(starts,function(st)tryCatch({
    q0 <- st/parscale
    f <- tryCatch(nlminb(q0,objective=fnq,gradient=grq,
      lower=lower/parscale,upper=upper/parscale,
      control=list(iter.max=maxit,eval.max=maxit*4L,rel.tol=1e-12,x.tol=1e-10)),
      error=function(e)list(par=q0,objective=fnq(q0)))
    q <- if(is.finite(f$objective)&&f$objective<=fnq(q0))f$par else q0
    polished <- .trivariate_unbounded_feasible_polish(q,fnq,grq,lower/parscale,upper/parscale,maxit)
    polished$par <- polished$par*parscale
    polished
  },error=function(e)e))

  initial_nll <- vapply(starts,unpack_nll,numeric(1))
  rows <- vector("list",length(fits)); candidates <- list()
  # Retain exact initial points in the candidate pool for diagnostics. They are
  # never called stationary merely because they are feasible.
  for(i in seq_along(starts)) if(is.finite(initial_nll[i]))
    candidates[[length(candidates)+1L]] <- list(i=i,par=starts[[i]],nll=initial_nll[i],
                                                convergence=NA_integer_,gradient_max=NA_real_,optimized=FALSE)
  for(i in seq_along(fits)) {
    f <- fits[[i]]
    if(inherits(f,"error")) {
      rows[[i]] <- data.frame(start=i,label=labels[i],initial_nll=initial_nll[i],nll=NA_real_,gradient_max=NA_real_,
                              convergence=999L,error=conditionMessage(f),stringsAsFactors=FALSE)
      next
    }
    nll <- unpack_nll(f$par)
    rows[[i]] <- data.frame(start=i,label=labels[i],initial_nll=initial_nll[i],nll=nll,gradient_max=f$gradient_max,
                            convergence=as.integer(f$convergence),error="",stringsAsFactors=FALSE)
    if(is.finite(nll)) candidates[[length(candidates)+1L]] <- list(i=i,par=f$par,nll=nll,
      convergence=as.integer(f$convergence),gradient_max=f$gradient_max,optimized=TRUE)
  }
  if(!length(candidates))stop("All endpoint-chart unrestricted candidates failed")
  stationary <- vapply(candidates,function(x)isTRUE(x$optimized)&&isTRUE(x$convergence==0L)&&
                         is.finite(x$gradient_max)&&x$gradient_max<1e-7,logical(1))
  all_nll <- vapply(candidates,function(x)x$nll,numeric(1))
  best_any_nll <- min(all_nll)
  best_stationary_nll <- if(any(stationary))min(all_nll[stationary]) else NA_real_
  pool <- if(any(stationary))which(stationary) else seq_along(candidates)
  jj <- pool[which.min(all_nll[pool])]
  winner <- candidates[[jj]]
  par <- winner$par
  zz <- .trivariate_unbounded_endpoint_unpack(par,lambda_max)
  dg <- .trivariate_unbounded_temporal_r_nll_from_covariances(input,zz$Sigma_P,zz$Sigma_E,TRUE)

  # Endpoint-interior diagnostics.  A finite Cholesky chart can approach a
  # singular endpoint by driving a log diagonal very negative.  Such a point
  # is not a regular interior MLE and must not be used for a chi-square LRT.
  evE <- eigen(zz$Sigma_E,symmetric=TRUE,only.values=TRUE)$values
  evM <- eigen(zz$Sigma_max,symmetric=TRUE,only.values=TRUE)$values
  relE <- min(evE)/max(max(evE),1e-12)
  relM <- min(evM)/max(max(evM),1e-12)
  interior <- is.finite(dg$min_total_factor)&&dg$min_total_factor>1e-8&&
              is.finite(relE)&&relE>1e-8&&is.finite(relM)&&relM>1e-8
  stationary_winner <- isTRUE(winner$optimized)&&isTRUE(winner$convergence==0L)&&
                       is.finite(winner$gradient_max)&&winner$gradient_max<1e-7

  out <- start_fit
  out$Sigma_P <- zz$Sigma_P; out$Sigma_E <- zz$Sigma_E; out$nll <- dg$nll
  out$par <- par; out$n_traits <- 3L; out$fit_ok <- is.finite(dg$nll)&&dg$min_total_factor>.trivariate_unbounded_temporal_r_factor_floor()
  out$gradient_max <- winner$gradient_max
  out$optimizer_converged <- stationary_winner && interior
  out$endpoint_stationary <- stationary_winner
  out$endpoint_interior <- interior
  out$optimizer_version <- "analytic_deep_endpoint_v6_3"
  out$optimizer_winner <- paste0(labels[winner$i],"_optim")
  out$winner_is_optimized <- TRUE
  out$convergence <- winner$convergence
  out$covariance_parameterization <- "trivariate_free_endpoint_cholesky"
  out$min_total_factor <- dg$min_total_factor
  out$min_eig_component <- dg$min_eig_component
  out$min_eig_residual <- dg$min_eig_residual
  out$endpoint_lambda_max <- lambda_max
  out$endpoint_min_eig_ratio_residual <- relE
  out$endpoint_min_eig_ratio_lambda_max <- relM
  out$optimizer_starts <- do.call(rbind,rows)
  out$optimizer_n_starts <- length(starts)
  out$best_any_nll <- best_any_nll
  out$best_stationary_nll <- best_stationary_nll
  best_any_j <- which.min(all_nll)
  best_any_ep <- candidates[[best_any_j]]
  best_any_zz <- .trivariate_unbounded_endpoint_unpack(best_any_ep$par,lambda_max)
  best_any_dg <- .trivariate_unbounded_temporal_r_nll_from_covariances(input,best_any_zz$Sigma_P,best_any_zz$Sigma_E,TRUE)
  out$best_any_candidate <- list(
    Sigma_P=trivariate_unbounded_temporal_symm(best_any_zz$Sigma_P),
    Sigma_E=trivariate_unbounded_temporal_symm(best_any_zz$Sigma_E),
    nll=as.numeric(best_any_nll),
    optimizer_winner=as.character(paste0(labels[best_any_ep$i],if(isTRUE(best_any_ep$optimized))"_optim" else "_initial")),
    optimizer_converged=isTRUE(stationary[best_any_j]),
    fit_ok=is.finite(best_any_nll),
    min_total_factor=as.numeric(best_any_dg$min_total_factor)
  )
  out$nonstationary_nll_advantage <- if(is.finite(best_stationary_nll))
    best_stationary_nll-best_any_nll else NA_real_
  out$r1_compensated_start_count <- 0L
  seed_idx <- which(labels=="normalized_best_any_boundary")
  out$boundary_seed_added <- length(seed_idx)>0L
  out$boundary_seed_initial_nll <- if(length(seed_idx)) initial_nll[seed_idx[1]] else NA_real_
  out$boundary_seed_optimized_nll <- if(length(seed_idx)) rows[[seed_idx[1]]]$nll[1] else NA_real_
  out$best_any_min_total_factor <- as.numeric(best_any_dg$min_total_factor)
  out$factor_floor <- .trivariate_unbounded_temporal_r_factor_floor()
  out
}


# ------------------------------------------------------------------
# Efficient score test of H0: r=1
# ------------------------------------------------------------------
# The unrestricted trivariate-unbounded likelihood can have a remote non-regular branch
# that approaches a singular total covariance when Sigma_P is allowed to be
# indefinite.  That pathology is irrelevant for a score test because the
# score test is evaluated entirely at the regular constrained null.  We use
# the expected Fisher information in the exact spectral likelihood and then
# eliminate nuisance parameters by the Schur complement.
.trivariate_unbounded_temporal_fisher_raw <- function(input, fit) {
  trivariate_unbounded_temporal_require(input,fit)
  P <- trivariate_unbounded_temporal_symm(fit$Sigma_P)
  E0 <- trivariate_unbounded_temporal_symm(fit$Sigma_E)
  B <- .trivariate_unbounded_sym_basis3()
  Ipp <- matrix(0,6L,6L); Ipe <- matrix(0,6L,6L); Iee <- matrix(0,6L,6L)
  gram6 <- function(Ai) {
    M <- lapply(B,function(X)Ai%*%X)
    G <- matrix(0,6L,6L)
    for(a in 1:6) for(b in a:6) {
      v <- .5*sum(M[[a]]*t(M[[b]]))
      G[a,b] <- G[b,a] <- v
    }
    G
  }
  for(lam in as.numeric(input$lambda)) {
    V <- trivariate_unbounded_temporal_symm(E0+lam*P)
    Ai <- tryCatch(solve(V),error=function(e)NULL)
    if(is.null(Ai)||any(!is.finite(Ai)))stop('Non-invertible total covariance in temporal-r Fisher information')
    G <- gram6(Ai)
    Ipp <- Ipp + lam^2*G
    Ipe <- Ipe + lam*G
    Iee <- Iee + G
  }
  Ei <- tryCatch(solve(E0),error=function(e)NULL)
  if(is.null(Ei)||any(!is.finite(Ei)))stop('Non-invertible residual covariance in temporal-r Fisher information')
  Iee <- Iee + as.numeric(input$n_perp)*gram6(Ei)
  out <- rbind(cbind(Ipp,Ipe),cbind(t(Ipe),Iee))
  trivariate_unbounded_temporal_symm(out)
}

.trivariate_unbounded_residual_raw_jacobian <- function(packed, m=3L) {
  packed <- as.numeric(packed)
  L <- matrix(0,m,m); pos <- vector('list',length(packed)); z <- 1L
  for(i in seq_len(m)) for(j in seq_len(i)) {
    L[i,j] <- if(i==j)exp(packed[z]) else packed[z]
    pos[[z]] <- c(i,j); z <- z+1L
  }
  extract_unique <- function(S)c(S[1,1],S[1,2],S[1,3],S[2,2],S[2,3],S[3,3])
  J <- matrix(0,6L,length(packed))
  for(k in seq_along(packed)) {
    ij <- pos[[k]]; dL <- matrix(0,m,m)
    dL[ij[1],ij[2]] <- if(ij[1]==ij[2])L[ij[1],ij[2]] else 1
    dS <- dL%*%t(L)+L%*%t(dL)
    J[,k] <- extract_unique(dS)
  }
  J
}

trivariate_unbounded_temporal_r_equal_1_score_test <- function(input, null_fit) {
  trivariate_unbounded_temporal_require(input,null_fit)
  dg <- .trivariate_unbounded_temporal_r_nll_from_covariances(input,null_fit$Sigma_P,null_fit$Sigma_E,TRUE)
  if(!is.finite(dg$nll)||dg$min_total_factor<=1e-8)
    stop('Score test requires a regular interior r=1 null fit')
  P <- trivariate_unbounded_temporal_symm(null_fit$Sigma_P)
  p11 <- as.numeric(P[1,1]); p22 <- as.numeric(P[2,2])
  if(!is.finite(p11)||!is.finite(p22)||p11<=0||p22<=0)
    stop('Score test requires positive early/late component marginals')
  root <- sqrt(p11*p22)
  # Full unrestricted coordinates at the exact null: log p11, log p22,
  # delta12, p13, p23, p33, followed by residual Cholesky coordinates.
  pp <- .trivariate_unbounded_rpar_pack_component(P,r_equal_1=FALSE)
  ep <- .trivariate_unbounded_rpar_pack_residual(null_fit$Sigma_E)
  par0 <- c(pp,ep)
  if(abs(par0[3])>1e-6*max(1,root))
    stop('Supplied null fit is not numerically on r=1')
  par0[3] <- 0
  g <- .trivariate_unbounded_rpar_gradient(input,par0,r_equal_1=FALSE) # raw full-sample NLL gradient

  # Stationarity must be assessed on the same scaled average-NLL coordinates
  # used by the optimizer.  The raw full-sample gradient grows with n_eff and
  # is therefore not directly comparable with optimizer convergence tolerances.
  # Keep both diagnostics: g_scaled for numerical stationarity and g for the
  # efficient-score algebra below.
  n_eff <- length(input$lambda)+input$n_perp
  S0 <- trivariate_unbounded_temporal_symm((crossprod(input$Z)+input$Yperp)/n_eff)
  cov_scale <- max(max(abs(S0)),1e-3)
  pscaleP_free <- c(1,1,rep(cov_scale,4L))
  pscaleE <- numeric(6L); zz_scale <- 1L
  for (ii_scale in 1:3) for (jj_scale in seq_len(ii_scale)) {
    pscaleE[zz_scale] <- if (ii_scale==jj_scale) 1 else sqrt(max(S0[ii_scale,ii_scale],1e-8))
    zz_scale <- zz_scale+1L
  }
  parscale_free <- c(pscaleP_free,pscaleE)
  g_scaled <- g*parscale_free/n_eff

  # Jacobian from the 12 smooth free coordinates to the 12 raw unique
  # covariance elements used by the spectral Fisher information.
  J <- matrix(0,12L,12L)
  J[1,1] <- p11
  J[2,1] <- .5*root; J[2,2] <- .5*root; J[2,3] <- 1
  J[3,4] <- 1
  J[4,2] <- p22
  J[5,5] <- 1
  J[6,6] <- 1
  J[7:12,7:12] <- .trivariate_unbounded_residual_raw_jacobian(ep,3L)
  Iraw <- .trivariate_unbounded_temporal_fisher_raw(input,null_fit)
  Ifree <- trivariate_unbounded_temporal_symm(t(J)%*%Iraw%*%J)

  target <- 3L; nuisance <- setdiff(seq_len(12L),target)
  Inn <- Ifree[nuisance,nuisance,drop=FALSE]
  ii <- .trivariate_unbounded_safe_information_inverse(Inn)
  if(ii$rank < length(nuisance))stop('Nuisance Fisher information is rank deficient in temporal-r score test')
  v <- ii$vcov
  Ieff <- as.numeric(Ifree[target,target]-Ifree[target,nuisance,drop=FALSE]%*%v%*%Ifree[nuisance,target,drop=FALSE])
  info_tol <- max(1e-12,1e-10*max(abs(diag(Ifree)),1))
  if(!is.finite(Ieff)||Ieff<=info_tol)stop('Non-positive efficient information for temporal-r score test')
  # Score of log likelihood is minus the NLL gradient.  Correct the target
  # score for any tiny residual nuisance gradient left by numerical fitting.
  U <- -as.numeric(g)
  Ueff <- as.numeric(U[target]-Ifree[target,nuisance,drop=FALSE]%*%v%*%U[nuisance])
  stat <- Ueff^2/Ieff
  p <- pchisq(stat,df=1,lower.tail=FALSE)
  list(
    statistic=as.numeric(stat),p_value=as.numeric(p),df=1L,
    signed_z=as.numeric(Ueff/sqrt(Ieff)),efficient_score=as.numeric(Ueff),
    efficient_information=as.numeric(Ieff),
    nuisance_gradient_max=max(abs(g_scaled[nuisance])),
    nuisance_gradient_max_raw=max(abs(g[nuisance])),
    target_gradient=as.numeric(g[target]),
    target_gradient_scaled=as.numeric(g_scaled[target]),
    nuisance_information_rank=as.integer(ii$rank),
    nuisance_information_condition=as.numeric(ii$condition_number),
    null_min_total_factor=as.numeric(dg$min_total_factor),
    ok=is.finite(stat)&&stat>=0&&is.finite(p)&&p>=0&&p<=1
  )
}

# Public null fitter retained under the previous function name.
trivariate_unbounded_fit_trivariate_r_equal_1 <- function(input, unrestricted_fit,
                                             maxit=2000L,
                                             extra_fits=list()) {
  .trivariate_unbounded_fit_trivariate_r_parameterization(
    input=input,start_fit=unrestricted_fit,r_equal_1=TRUE,
    extra_fits=extra_fits,maxit=maxit,label_prefix="r1_null"
  )
}

# Unconstrained disease-level r estimate and efficient 1-df score test of
# H0:r=1. The unrestricted fit is refined to obtain a regular interior point
# estimate and SE. The primary hypothesis test is evaluated at the regular
# constrained null, so a remote singular branch of the unrestricted likelihood
# cannot invalidate disease-level r=1 inference. A global LRT is diagnostic.
trivariate_unbounded_temporal_unconstrained_r_inference <- function(input, fit, ai_result=NULL,
                                                       maxit=2000L,
                                                       nesting_tolerance=1e-6,
                                                       max_nesting_refits=4L) {
  trivariate_unbounded_temporal_require(input,fit)
  dg_initial <- unbounded_reml_fullK_nll_from_covariances(input,fit$Sigma_P,fit$Sigma_E,TRUE)
  fit0 <- fit
  fit0$nll <- dg_initial$nll
  fit0$fit_ok <- is.finite(dg_initial$nll) && dg_initial$min_total_factor>1e-10

  Sp0 <- trivariate_unbounded_temporal_symm(fit0$Sigma_P)
  p11_0 <- as.numeric(Sp0[1,1]); p12_0 <- as.numeric(Sp0[1,2]); p22_0 <- as.numeric(Sp0[2,2])
  marg0 <- all(is.finite(c(p11_0,p12_0,p22_0))) && p11_0>0 && p22_0>0
  r_initial <- if (marg0) p12_0/sqrt(p11_0*p22_0) else NA_real_

  # If r itself is undefined, retain the original trivariate-unbounded fit for magnitude
  # inference and return an explicit non-testable correlation record.
  if (!marg0) {
    ai_used <- if (!is.null(ai_result)) ai_result else trivariate_unbounded_temporal_ai_vcov(input,fit0)
    summary <- data.frame(
      optimizer_version="analytic_score_v7",
      free_optimizer_converged=FALSE,null_optimizer_converged=FALSE,
      null_global_regularity_ok=FALSE,null_boundary_competitor_advantage=NA_real_,
      free_gradient_max=NA_real_,null_gradient_max=NA_real_,free_global_regularity_ok=FALSE,
      r_temporal=NA_real_,r_temporal_initial=NA_real_,r_temporal_shift_after_refinement=NA_real_,
      r_se=NA_real_,r_CI_low=NA_real_,r_CI_high=NA_real_,
      r_se_method="delta_method_from_trivariate_unbounded_lowrank_REML_AI",
      rho_parameterization="normalized_unconstrained_trivariate_unbounded_lowrank_REML",
      r_marginals_positive=FALSE,r_se_ok=FALSE,r_estimate_outside_unit_interval=NA,
      correlation_kernel_variance_0to5=p11_0,
      correlation_kernel_variance_5to10=p22_0,
      correlation_kernel_covariance=p12_0,
      nll_r_free_initial=dg_initial$nll,nll_r_free=dg_initial$nll,
      nll_free_refinement_gain=0,free_refined_for_r1_test=FALSE,
      free_refit_parameterization="not_run_nonpositive_marginal",
      nll_r_equal_1=NA_real_,r1_nesting_gap_nll=NA_real_,
      score_r_equal_1=NA_real_,p_score_r_equal_1=NA_real_,score_signed_z=NA_real_,
      score_effective_information=NA_real_,score_nuisance_gradient_max=NA_real_,
      score_nuisance_gradient_max_raw=NA_real_,score_nuisance_information_rank=NA_integer_,r1_score_test_ok=FALSE,
      p_r_equal_1=NA_real_,r_equal_1_df=1L,
      r_equal_1_reference="efficient_score_chi_square_1",
      LRT_r_equal_1=NA_real_,p_LRT_r_equal_1=NA_real_,r1_lrt_ok=FALSE,r1_lrt_error=NA_character_,
      r1_test_ok=FALSE,
      free_dominates_null=NA,free_fit_ok=isTRUE(fit0$fit_ok),null_fit_ok=FALSE,
      free_min_total_factor=dg_initial$min_total_factor,null_min_total_factor=NA_real_,
      free_optimizer_winner=as.character(if(!is.null(fit0$optimizer_winner))fit0$optimizer_winner else NA_character_),
      null_optimizer_winner=NA_character_,nesting_refit_iterations=0L,
      r1_test_error="r undefined because an interval component marginal is non-positive",
      stringsAsFactors=FALSE
    )
    return(list(summary=summary,free_fit=fit0,null_fit=NULL,ai=ai_used,
                LRT=NA_real_,p_chisq1=NA_real_))
  }

  # First refine the unrestricted fit in a parameterization that is equivalent
  # to arbitrary p12 when p11,p22>0.  The exact saved fit is included as an
  # initial candidate, so the refined likelihood cannot be worse numerically.
  is_regular_free <- function(z) isTRUE(z$optimizer_converged)&&isTRUE(z$fit_ok)&&
    is.finite(z$min_total_factor)&&z$min_total_factor>1e-8
  choose_free_refinement <- function(start,extras=list()) {
    fn <- tryCatch(
      .trivariate_unbounded_fit_trivariate_r_parameterization(input,start,r_equal_1=FALSE,
        extra_fits=extras,maxit=maxit),
      error=function(e)structure(list(error=conditionMessage(e)),class="rfree_error")
    )
    # Run the normalized chart first.  If it finds a lower-NLL candidate at
    # the total-covariance wall, carry the ACTUAL covariance matrices into the
    # endpoint chart.  v6.1 retained only that candidate's NLL, so the smooth
    # endpoint optimizer never had a chance to enter the relevant likelihood
    # basin for cases such as E11.
    endpoint_extras <- extras
    if (!inherits(fn,"rfree_error") && !is.null(fn$best_any_candidate) &&
        is.finite(fn$best_any_candidate$nll)) {
      bc <- fn$best_any_candidate
      bc$endpoint_seed_label <- "normalized_best_any_boundary"
      endpoint_extras <- c(endpoint_extras,list(bc))
    }
    fe <- tryCatch(
      .trivariate_unbounded_fit_trivariate_free_endpoint(input,start,extra_fits=endpoint_extras,maxit=maxit),
      error=function(e)structure(list(error=conditionMessage(e)),class="rfree_error")
    )
    cc <- Filter(function(z)!inherits(z,"rfree_error")&&is.finite(z$nll),
                 list(normalized=fn,endpoint=fe))
    if(!length(cc)) {
      msgs <- c(if(inherits(fn,"rfree_error"))fn$error,
                if(inherits(fe,"rfree_error"))fe$error)
      stop("Unrestricted refinement failed in both charts: ",paste(msgs,collapse=" | "))
    }
    reg <- vapply(cc,is_regular_free,logical(1))
    if(any(reg)) {
      rr <- cc[reg]; pick <- names(rr)[which.min(vapply(rr,function(z)z$nll,numeric(1)))]
      ff <- rr[[pick]]
    } else {
      pick <- names(cc)[which.min(vapply(cc,function(z)z$nll,numeric(1)))]
      ff <- cc[[pick]]
    }
    best_any <- min(vapply(cc,function(z){
      x<-if(!is.null(z$best_any_nll))z$best_any_nll else z$nll
      as.numeric(x)
    },numeric(1)),na.rm=TRUE)
    adv <- as.numeric(ff$nll)-best_any
    list(fit=ff,chart=pick,best_any_nll=best_any,
         boundary_competitor_advantage=adv,
         global_regularity_ok=is_regular_free(ff)&&is.finite(adv)&&adv<=1e-4,
         normalized=fn,endpoint=fe)
  }

  chosen_free <- choose_free_refinement(fit0)
  free <- chosen_free$fit
  free_chart <- chosen_free$chart
  best_any_free_nll <- chosen_free$best_any_nll
  boundary_competitor_advantage <- chosen_free$boundary_competitor_advantage
  free_global_regularity_ok <- chosen_free$global_regularity_ok
  free_norm_diag <- chosen_free$normalized
  free_endpoint_diag <- chosen_free$endpoint


  null <- tryCatch(
    trivariate_unbounded_fit_trivariate_r_equal_1(input,free,maxit=maxit),
    error=function(e)structure(list(error=conditionMessage(e)),class="r1_error")
  )

  nesting_iter <- 0L
  if (!inherits(null,"r1_error")) {
    # If the freshly optimized null beats the free solution, feed that exact
    # null point back into the free optimizer.  Because delta12=0 is a legal
    # unrestricted point, this restores numerical nesting without changing the
    # statistical model.  Re-optimize the null from the improved free fit and
    # iterate only if it finds an even better nuisance optimum.
    while (nesting_iter < as.integer(max_nesting_refits)) {
      gap <- as.numeric(null$nll)-as.numeric(free$nll)
      if (is.finite(gap) && gap >= -nesting_tolerance) break
      nesting_iter <- nesting_iter+1L
      free_new <- tryCatch(choose_free_refinement(free,list(null)),error=function(e)NULL)
      if (!is.null(free_new) && is.finite(free_new$fit$nll) &&
          free_new$fit$nll <= free$nll+nesting_tolerance) {
        free <- free_new$fit
        free_chart <- free_new$chart
        best_any_free_nll <- free_new$best_any_nll
        boundary_competitor_advantage <- free_new$boundary_competitor_advantage
        free_global_regularity_ok <- free_new$global_regularity_ok
        free_norm_diag <- free_new$normalized
        free_endpoint_diag <- free_new$endpoint
      }
      null_new <- tryCatch(
        trivariate_unbounded_fit_trivariate_r_equal_1(input,free,maxit=maxit,extra_fits=list(null)),
        error=function(e)NULL
      )
      if (!is.null(null_new) && is.finite(null_new$nll) && null_new$nll <= null$nll+nesting_tolerance)
        null <- null_new
    }

    # Final exact-nesting pass.  Supplying the final null as an initial free
    # candidate guarantees NLL_free <= NLL_null up to floating-point error.
    gap <- as.numeric(null$nll)-as.numeric(free$nll)
    if (!is.finite(gap) || gap < -nesting_tolerance) {
      free_last <- tryCatch(choose_free_refinement(free,list(null)),error=function(e)NULL)
      if (!is.null(free_last) && is.finite(free_last$fit$nll)) {
        free <- free_last$fit
        free_chart <- free_last$chart
        best_any_free_nll <- free_last$best_any_nll
        boundary_competitor_advantage <- free_last$boundary_competitor_advantage
        free_global_regularity_ok <- free_last$global_regularity_ok
        free_norm_diag <- free_last$normalized
        free_endpoint_diag <- free_last$endpoint
      }
    }
  }

  # Separate LOCAL regularity of the interior estimating-equation root from
  # GLOBAL regularity of the unrestricted likelihood.  A remote singular
  # branch can make the global MLE non-attained without invalidating the local
  # regular r estimate or a score test evaluated at a regular r=1 null.
  dg_free <- unbounded_reml_fullK_nll_from_covariances(input,free$Sigma_P,free$Sigma_E,TRUE)
  free$nll <- dg_free$nll
  free_local_regular <- isTRUE(free$optimizer_converged) && isTRUE(free$fit_ok) &&
    is.finite(dg_free$nll) && is.finite(dg_free$min_total_factor) && dg_free$min_total_factor>1e-8
  free_lrt_regular <- free_local_regular && isTRUE(free_global_regularity_ok)

  # Magnitude inference remains conservative: do not let an r-specific branch
  # search alter established interval PDVs unless the unrestricted likelihood
  # is globally regular.  Correlation SEs, however, use the regular local root.
  fit_for_interval <- if(free_lrt_regular)free else fit0
  ai_interval <- if(free_lrt_regular) trivariate_unbounded_temporal_ai_vcov(input,free) else
    if(!is.null(ai_result)) ai_result else trivariate_unbounded_temporal_ai_vcov(input,fit0)
  ai_r <- if(free_local_regular) trivariate_unbounded_temporal_ai_vcov(input,free) else ai_interval

  Sp <- trivariate_unbounded_temporal_symm(free$Sigma_P)
  p11 <- as.numeric(Sp[1,1]); p12 <- as.numeric(Sp[1,2]); p22 <- as.numeric(Sp[2,2])
  marginals_positive_candidate <- all(is.finite(c(p11,p12,p22))) && p11>0 && p22>0
  r_candidate <- if (marginals_positive_candidate) p12/sqrt(p11*p22) else NA_real_
  marginals_positive <- free_local_regular && marginals_positive_candidate
  r_hat <- if (marginals_positive) r_candidate else NA_real_

  r_se <- r_ci_low <- r_ci_high <- NA_real_
  if (is.finite(r_hat)) {
    # AI ordering for Sigma_P is p11,p12,p13,p22,p23,p33.
    V <- trivariate_unbounded_temporal_symm(ai_r$vcov[c(1L,2L,4L),c(1L,2L,4L),drop=FALSE])
    g <- c(-0.5*r_hat/p11,1/sqrt(p11*p22),-0.5*r_hat/p22)
    vr <- as.numeric(t(g)%*%V%*%g)
    vtol <- 1e-10*max(1,abs(vr))
    if (is.finite(vr) && vr>=-vtol) {
      r_se <- sqrt(max(vr,0))
      r_ci_low <- r_hat-1.96*r_se
      r_ci_high <- r_hat+1.96*r_se
    }
  }
  null_boundary_advantage <- if(!inherits(null,"r1_error")&&!is.null(null$nonstationary_nll_advantage))
    as.numeric(null$nonstationary_nll_advantage) else NA_real_
  null_global_regularity_ok <- !inherits(null,"r1_error") && isTRUE(null$fit_ok) &&
    is.finite(null$nll) && isTRUE(null$optimizer_converged) &&
    is.finite(null$min_total_factor) && null$min_total_factor>1e-8 &&
    (!is.finite(null_boundary_advantage) || null_boundary_advantage<=1e-4)
  null_ok <- isTRUE(null_global_regularity_ok)
  null_nll <- if (null_ok) as.numeric(null$nll) else NA_real_
  gap_nll <- if (null_ok) null_nll-dg_free$nll else NA_real_
  free_dominates_null <- is.finite(gap_nll) && gap_nll >= -nesting_tolerance

  # Retain the ordinary global LRT only as a diagnostic when a regular global
  # unrestricted maximum exists.  The PRIMARY H0:r=1 test is the efficient
  # score test below, evaluated entirely at the regular null.
  LRT <- if (free_dominates_null && free_lrt_regular) max(0,2*gap_nll) else NA_real_
  p_lrt <- if (is.finite(LRT)) pchisq(LRT,df=1,lower.tail=FALSE) else NA_real_
  lrt_ok <- free_lrt_regular && null_ok && free_dominates_null && is.finite(p_lrt)

  score <- if(null_ok) tryCatch(
    trivariate_unbounded_temporal_r_equal_1_score_test(input,null),
    error=function(e)structure(list(error=conditionMessage(e)),class='r1_score_error')
  ) else structure(list(error='r=1 null fit is not regular'),class='r1_score_error')
  score_ok <- !inherits(score,'r1_score_error') && isTRUE(score$ok)
  score_stat <- if(score_ok)as.numeric(score$statistic) else NA_real_
  p_score <- if(score_ok)as.numeric(score$p_value) else NA_real_
  score_z <- if(score_ok)as.numeric(score$signed_z) else NA_real_
  score_info <- if(score_ok)as.numeric(score$efficient_information) else NA_real_
  score_ngrad <- if(score_ok)as.numeric(score$nuisance_gradient_max) else NA_real_
  score_ngrad_raw <- if(score_ok)as.numeric(score$nuisance_gradient_max_raw) else NA_real_
  score_rank <- if(score_ok)as.integer(score$nuisance_information_rank) else NA_integer_
  r_se_ok <- is.finite(r_se) && r_se>=0
  test_ok <- free_local_regular && marginals_positive && is.finite(r_hat) && r_se_ok && null_ok && score_ok
  ai_used <- ai_interval

  refinement_gain <- dg_initial$nll-dg_free$nll
  refined <- is.finite(refinement_gain) && refinement_gain > nesting_tolerance

  # Primary score-test error and separate global-LRT diagnostic error.
  err <- ""
  if (!isTRUE(free_local_regular))
    err <- paste0("Unrestricted local optimizer not stationary/interior; chart=",free_chart,
                  "; scaled gradient=",free$gradient_max,
                  "; min_total_factor=",format(dg_free$min_total_factor,digits=8))
  if (inherits(null,"r1_error")) err <- null$error
  if (!inherits(null,"r1_error") && !null_ok)
    err <- paste0(
      "r=1 optimizer returned a non-usable fit: nll=",
      format(as.numeric(null$nll),digits=8),
      "; min_total_factor=",format(as.numeric(null$min_total_factor),digits=8),
      "; boundary_competitor_advantage=",format(null_boundary_advantage,digits=8),
      "; winner=",as.character(if(!is.null(null$optimizer_winner))null$optimizer_winner else NA_character_)
    )
  if (null_ok && inherits(score,'r1_score_error')) err <- score$error
  if (null_ok && !inherits(score,'r1_score_error') && !isTRUE(score_ok))
    err <- "Efficient r=1 score test returned non-finite inference"

  lrt_err <- ""
  if (free_local_regular && !isTRUE(free_global_regularity_ok)) {
    floor_hit <- !inherits(free_endpoint_diag,"rfree_error") &&
      !is.null(free_endpoint_diag$best_any_min_total_factor) &&
      is.finite(free_endpoint_diag$best_any_min_total_factor) &&
      free_endpoint_diag$best_any_min_total_factor <= 10*.trivariate_unbounded_temporal_r_factor_floor()
    lrt_err <- paste0("Global unrestricted likelihood has a lower non-regular covariance-boundary competitor by ",
                  format(boundary_competitor_advantage,digits=8)," NLL units",
                  if(floor_hit)paste0(" and the deep endpoint search reached the numerical factor floor (",
                    format(.trivariate_unbounded_temporal_r_factor_floor(),scientific=TRUE),")") else "",
                  "; global LRT withheld")
  }
  if (!inherits(null,"r1_error") && null_ok && free_lrt_regular && !free_dominates_null)
    lrt_err <- paste0("Numerical nesting failure after refinement: NLL_null-NLL_free=",format(gap_nll,digits=8))

  summary <- data.frame(
    optimizer_version="analytic_score_v7",
    free_optimizer_converged=free_local_regular,
    null_optimizer_converged=!inherits(null,"r1_error") && isTRUE(null$optimizer_converged),
    null_global_regularity_ok=null_global_regularity_ok,
    null_boundary_competitor_advantage=null_boundary_advantage,
    free_gradient_max=free$gradient_max,
    null_gradient_max=if(!inherits(null,"r1_error"))null$gradient_max else NA_real_,
    r_temporal=r_hat,
    r_temporal_candidate=r_candidate,
    r_temporal_initial=r_initial,
    r_temporal_shift_after_refinement=r_hat-r_initial,
    r_se=r_se,r_CI_low=r_ci_low,r_CI_high=r_ci_high,
    r_se_method="delta_method_from_trivariate_unbounded_lowrank_REML_AI",
    rho_parameterization="normalized_unconstrained_trivariate_unbounded_lowrank_REML",
    r_marginals_positive=marginals_positive,
    r_se_ok=r_se_ok,
    r_estimate_outside_unit_interval=is.finite(r_hat)&&abs(r_hat)>1,
    correlation_kernel_variance_0to5=p11,
    correlation_kernel_variance_5to10=p22,
    correlation_kernel_covariance=p12,
    nll_r_free_initial=dg_initial$nll,
    nll_r_free=dg_free$nll,
    nll_free_refinement_gain=refinement_gain,
    free_refined_for_r1_test=refined,
    free_refit_parameterization=as.character(if(!is.null(free$covariance_parameterization))free$covariance_parameterization else NA_character_),
    free_optimizer_chart=free_chart,
    free_global_regularity_ok=free_global_regularity_ok,
    free_best_any_nll=best_any_free_nll,
    free_boundary_competitor_advantage=boundary_competitor_advantage,
    free_normalized_nll=as.numeric(if(!inherits(free_norm_diag,"rfree_error"))free_norm_diag$nll else NA_real_),
    free_normalized_converged=as.logical(if(!inherits(free_norm_diag,"rfree_error"))free_norm_diag$optimizer_converged else FALSE),
    free_normalized_min_total_factor=as.numeric(if(!inherits(free_norm_diag,"rfree_error"))free_norm_diag$min_total_factor else NA_real_),
    free_normalized_nonstationary_advantage=as.numeric(if(!inherits(free_norm_diag,"rfree_error")&&!is.null(free_norm_diag$nonstationary_nll_advantage))free_norm_diag$nonstationary_nll_advantage else NA_real_),
    free_endpoint_nll=as.numeric(if(!inherits(free_endpoint_diag,"rfree_error"))free_endpoint_diag$nll else NA_real_),
    free_endpoint_converged=as.logical(if(!inherits(free_endpoint_diag,"rfree_error"))free_endpoint_diag$optimizer_converged else FALSE),
    free_endpoint_stationary=as.logical(if(!inherits(free_endpoint_diag,"rfree_error")&&!is.null(free_endpoint_diag$endpoint_stationary))free_endpoint_diag$endpoint_stationary else FALSE),
    free_endpoint_interior=as.logical(if(!inherits(free_endpoint_diag,"rfree_error")&&!is.null(free_endpoint_diag$endpoint_interior))free_endpoint_diag$endpoint_interior else FALSE),
    free_endpoint_min_total_factor=as.numeric(if(!inherits(free_endpoint_diag,"rfree_error"))free_endpoint_diag$min_total_factor else NA_real_),
    free_endpoint_min_eig_ratio_residual=as.numeric(if(!inherits(free_endpoint_diag,"rfree_error")&&!is.null(free_endpoint_diag$endpoint_min_eig_ratio_residual))free_endpoint_diag$endpoint_min_eig_ratio_residual else NA_real_),
    free_endpoint_min_eig_ratio_lambda_max=as.numeric(if(!inherits(free_endpoint_diag,"rfree_error")&&!is.null(free_endpoint_diag$endpoint_min_eig_ratio_lambda_max))free_endpoint_diag$endpoint_min_eig_ratio_lambda_max else NA_real_),
    free_boundary_seed_handoff=as.logical(!inherits(free_norm_diag,"rfree_error") && !is.null(free_norm_diag$best_any_candidate) && is.finite(free_norm_diag$best_any_candidate$nll)),
    free_boundary_seed_nll=as.numeric(if(!inherits(free_norm_diag,"rfree_error") && !is.null(free_norm_diag$best_any_candidate)) free_norm_diag$best_any_candidate$nll else NA_real_),
    free_endpoint_boundary_seed_added=as.logical(if(!inherits(free_endpoint_diag,"rfree_error")&&!is.null(free_endpoint_diag$boundary_seed_added))free_endpoint_diag$boundary_seed_added else FALSE),
    free_endpoint_boundary_seed_initial_nll=as.numeric(if(!inherits(free_endpoint_diag,"rfree_error")&&!is.null(free_endpoint_diag$boundary_seed_initial_nll))free_endpoint_diag$boundary_seed_initial_nll else NA_real_),
    free_endpoint_boundary_seed_optimized_nll=as.numeric(if(!inherits(free_endpoint_diag,"rfree_error")&&!is.null(free_endpoint_diag$boundary_seed_optimized_nll))free_endpoint_diag$boundary_seed_optimized_nll else NA_real_),
    free_endpoint_best_any_nll=as.numeric(if(!inherits(free_endpoint_diag,"rfree_error")&&!is.null(free_endpoint_diag$best_any_nll))free_endpoint_diag$best_any_nll else NA_real_),
    free_endpoint_best_any_min_total_factor=as.numeric(if(!inherits(free_endpoint_diag,"rfree_error")&&!is.null(free_endpoint_diag$best_any_min_total_factor))free_endpoint_diag$best_any_min_total_factor else NA_real_),
    temporal_r_factor_floor=.trivariate_unbounded_temporal_r_factor_floor(),
    nll_r_equal_1=null_nll,
    r1_nesting_gap_nll=gap_nll,
    # Primary disease-level H0:r=1 inference is the efficient score test.
    score_r_equal_1=score_stat,p_score_r_equal_1=p_score,score_signed_z=score_z,
    score_effective_information=score_info,score_nuisance_gradient_max=score_ngrad,
    score_nuisance_gradient_max_raw=score_ngrad_raw,
    score_nuisance_information_rank=score_rank,r1_score_test_ok=score_ok,
    p_r_equal_1=p_score,r_equal_1_df=1L,
    r_equal_1_reference="efficient_score_chi_square_1",
    # The global LRT is retained only as a diagnostic when its unrestricted
    # maximum is regular.
    LRT_r_equal_1=LRT,p_LRT_r_equal_1=p_lrt,r1_lrt_ok=lrt_ok,r1_lrt_error=lrt_err,
    r1_test_ok=test_ok,free_dominates_null=free_dominates_null,
    free_fit_ok=isTRUE(free$fit_ok),null_fit_ok=null_ok,
    free_min_total_factor=dg_free$min_total_factor,
    null_min_total_factor=if(null_ok)null$min_total_factor else NA_real_,
    free_optimizer_winner=as.character(if(!is.null(free$optimizer_winner))free$optimizer_winner else NA_character_),
    null_optimizer_winner=if(!inherits(null,"r1_error"))as.character(null$optimizer_winner) else NA_character_,
    free_optimizer_n_starts=as.integer(if(!is.null(free$optimizer_n_starts))free$optimizer_n_starts else NA_integer_),
    null_optimizer_n_starts=as.integer(if(!inherits(null,"r1_error")&&!is.null(null$optimizer_n_starts))null$optimizer_n_starts else NA_integer_),
    r1_compensated_start_count=as.integer(if(!inherits(null,"r1_error")&&!is.null(null$r1_compensated_start_count))null$r1_compensated_start_count else NA_integer_),
    nesting_refit_iterations=nesting_iter,
    r1_test_error=err,
    stringsAsFactors=FALSE
  )

  list(
    summary=summary,
    free_fit=free,
    fit_for_interval_inference=fit_for_interval,
    null_fit=if(!inherits(null,"r1_error"))null else NULL,
    ai=ai_used,
    LRT=LRT,
    p_chisq1=p_score
  )
}
