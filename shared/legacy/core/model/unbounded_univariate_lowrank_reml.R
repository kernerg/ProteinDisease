source(file.path(Sys.getenv("PROTEINDISEASE_PAPER_PACKAGE_ROOT"),"core","model","pdv_fisher_inference.R"))
# ============================================================
# Canonical univariate unbounded low-rank REML
# ============================================================
# Scalar analogue of the multivariate unbounded estimator.  The kernel
# coefficient V_K may be negative.  Residual variance and every total spectral
# variance V_E + lambda_j V_K must remain positive.
#
# This is the canonical implementation used by simulation validation and any
# future real-data univariate-unbounded analysis.

.univ_unbounded_or <- function(x,y) if(is.null(x)||!length(x)) y else x

fit_univariate_unbounded_lowrank_reml_spectral <- function(z, y_perp_ss, lambda,
                                                           n_perp, n_eff,
                                                           maxit=800L,
                                                           total_variance_floor=1e-10) {
  z <- as.numeric(z); lambda <- as.numeric(lambda)
  n_perp <- as.integer(n_perp); n_eff <- as.integer(n_eff)
  if (length(z)!=length(lambda)) stop("z/lambda length mismatch")
  if (n_perp<0L || n_eff != length(lambda)+n_perp) stop("Invalid univariate spectral dimensions")
  if (!is.finite(y_perp_ss) || y_perp_ss<0) stop("Invalid y_perp_ss")
  total_ss <- sum(z^2)+y_perp_ss
  vy <- max(total_ss/max(n_eff,1L),1e-8)
  kt <- if(n_eff>0) sum(lambda)/n_eff else NA_real_

  nll_raw <- function(VK, VE) {
    if (!is.finite(VK) || !is.finite(VE) || VE<=0) return(1e100)
    d <- VE + lambda*VK
    if (any(!is.finite(d)) || (length(d) && min(d)<=total_variance_floor)) return(1e100)
    val <- .5*(sum(log(d)+z^2/d)+n_perp*log(VE)+y_perp_ss/VE+n_eff*log(2*pi))
    if(is.finite(val)) val else 1e100
  }

  # PSD-constrained scalar reference.
  fn_psd <- function(par) nll_raw(exp(par[1]), exp(par[2]))
  starts_psd <- rbind(log(c(vy*.05,vy*.95)),log(c(vy*.20,vy*.80)),log(c(vy*.50,vy*.50)))
  fits_psd <- lapply(seq_len(nrow(starts_psd)),function(i)tryCatch(
    optim(starts_psd[i,],fn_psd,method="BFGS",control=list(maxit=maxit)),error=function(e)e))
  vals_psd <- vapply(fits_psd,function(f)if(inherits(f,"error"))Inf else fn_psd(f$par),numeric(1))
  if(!any(is.finite(vals_psd)))stop("All PSD univariate REML starts failed")
  fpsd <- fits_psd[[which.min(vals_psd)]]
  VK_psd <- exp(fpsd$par[1]); VE_psd <- exp(fpsd$par[2]); nll_psd <- nll_raw(VK_psd,VE_psd)

  fn <- function(par) nll_raw(par[1], exp(2*par[2]))
  gbound <- max(1,20*vy,20*abs(VK_psd))
  starts <- list(c(VK_psd,.5*log(VE_psd)),c(0,.5*log(vy)),c(-.05*vy,.5*log(vy)))
  fits <- lapply(starts,function(st)tryCatch(
    optim(st,fn,method="L-BFGS-B",lower=c(-gbound,-15),upper=c(gbound,3),
          control=list(maxit=maxit,fnscale=max(n_eff,1L),parscale=c(max(vy,1e-3),1))),
    error=function(e)e))

  candidates <- list(list(par=c(VK_psd,.5*log(VE_psd)),convergence=0L,label="psd_reference",optimized=FALSE))
  for(i in seq_along(fits)) if(!inherits(fits[[i]],"error")) {
    ff <- fits[[i]]; ff$label <- paste0("unbounded_start_",i); ff$optimized <- TRUE
    candidates[[length(candidates)+1L]] <- ff
  }
  vals <- vapply(candidates,function(x)fn(x$par),numeric(1))
  if(!any(is.finite(vals)))stop("All unbounded univariate REML starts failed")
  bestval <- min(vals); tol <- max(1e-8,1e-10*max(1,abs(bestval)))
  tied <- which(vals<=bestval+tol)
  conv <- tied[vapply(candidates[tied],function(x)isTRUE(x$optimized)&&isTRUE(as.integer(x$convergence)==0L),logical(1))]
  winner <- if(length(conv)) conv[which.min(vals[conv])] else tied[which.min(vals[tied])]
  b <- candidates[[winner]]
  VK <- as.numeric(b$par[1]); VE <- exp(2*as.numeric(b$par[2])); nll <- nll_raw(VK,VE)
  min_total <- if(length(lambda))min(VE+lambda*VK) else VE
  den_trace <- VE+VK*kt

  sefit <- paper_spectral_pdv_inference(matrix(VK,1,1),matrix(VE,1,1),lambda,n_perp,1)
  list(
    se_h2_observed_trace=sefit$se_observed,se_method=sefit$se_method,se_status=sefit$se_status,
    V_K=VK, V_E=VE, Vg=VK, Ve=VE,
    kernel_trace=kt,
    h2_observed_trace=if(is.finite(den_trace)&&den_trace>0)VK*kt/den_trace else NA_real_,
    h2_obs_trace=if(is.finite(den_trace)&&den_trace>0)VK*kt/den_trace else NA_real_,
    h2_observed_coefficient=if(is.finite(VK+VE)&&(VK+VE)!=0)VK/(VK+VE) else NA_real_,
    h2_obs_coefficient=if(is.finite(VK+VE)&&(VK+VE)!=0)VK/(VK+VE) else NA_real_,
    nll=nll,
    convergence=as.integer(.univ_unbounded_or(b$convergence,0L)),
    fit_ok=is.finite(nll)&&VE>0&&is.finite(min_total)&&min_total>total_variance_floor,
    optimizer_winner=.univ_unbounded_or(b$label,"unknown"),
    min_total_spectral_variance=min_total,
    nll_gain_vs_psd=nll_psd-nll,
    constrained_Vg=VK_psd, constrained_Ve=VE_psd,
    constrained_nll=nll_psd,
    constrained_h2_obs_trace=(VK_psd*kt)/(VK_psd*kt+VE_psd),
    constrained_h2_obs_coefficient=VK_psd/(VK_psd+VE_psd),
    estimator="univariate_unbounded_lowrank_REML"
  )
}

fit_univariate_unbounded_lowrank_reml <- function(y_res, U, lambda, n_eff, maxit=800L) {
  y_res <- as.numeric(y_res); U <- as.matrix(U); lambda <- as.numeric(lambda)
  if(nrow(U)!=length(y_res) || ncol(U)!=length(lambda))stop("y/U/lambda dimension mismatch")
  z <- as.numeric(crossprod(U,y_res))
  y_perp_ss <- max(sum(y_res^2)-sum(z^2),0)
  n_perp <- as.integer(n_eff-length(lambda))
  fit_univariate_unbounded_lowrank_reml_spectral(z,y_perp_ss,lambda,n_perp,n_eff,maxit=maxit)
}
