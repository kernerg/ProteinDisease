#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

`%||%` <- function(x,y) if (is.null(x) || !length(x)) y else x
sim_symm <- function(x) (as.matrix(x)+t(as.matrix(x)))/2
sim_clamp <- function(x,lo,hi) pmin(pmax(x,lo),hi)

sim_read_config <- function(config_file) {
  e <- new.env(parent=baseenv())
  sys.source(normalizePath(config_file), envir=e)
  as.list(e)
}

sim_design_root <- function(cfg, design) {
  file.path(cfg$SIMULATION_PDV_RP_ROOT, as.character(design))
}

sim_manifest_dir <- function(cfg, design) file.path(sim_design_root(cfg,design), "manifests")
sim_result_dir <- function(cfg, design) file.path(sim_design_root(cfg,design), "results")
sim_summary_dir <- function(cfg, design) file.path(sim_design_root(cfg,design), "summary")
sim_figure_dir <- function(cfg, design) file.path(sim_design_root(cfg,design), "figures")

sim_geometry_file <- function(cfg, geometry_id) {
  file.path(cfg$SIMULATION_PDV_RP_GEOMETRY_ROOT, paste0(geometry_id,".rds"))
}

sim_standardize_columns <- function(X) {
  X <- as.matrix(X)
  mu <- colMeans(X)
  ss <- apply(X,2,sd)
  if (any(!is.finite(ss) | ss<=0)) stop("Non-variable synthetic protein column")
  X <- sweep(X,2,mu,"-")
  X <- sweep(X,2,ss,"/")
  storage.mode(X) <- "double"
  X
}

sim_build_geometry_object <- function(N,P,module_count,module_rho,seed,geometry_id) {
  # A seed identifies the simulated sample independently of the outcome seed.
  set.seed(seed)
  N <- as.integer(N)
  P <- as.integer(P)
  module_count <- as.integer(module_count)
  if (N<100L || P<10L || module_count<1L || module_count>P) stop("Invalid synthetic geometry dimensions")
  if (!is.finite(module_rho) || module_rho<0 || module_rho>=1) stop("module_rho must be in [0,1)")

  # Simulate age and build the fixed-effect design used by the paper simulations.
  age <- pmin(pmax(rnorm(N,55,7.5),40),75)
  age_z <- as.numeric(scale(age))
  C <- cbind(Intercept=1, AGE=age_z)
  qrC <- qr(C)
  n_eff <- N-qrC$rank

  # Each module contributes a shared signal. Protein-specific noise supplies
  # the rest of each column's variance.
  module_index <- rep(seq_len(module_count), length.out=P)
  F <- matrix(rnorm(N*module_count),N,module_count)
  E <- matrix(rnorm(N*P),N,P)
  X <- sqrt(module_rho)*F[,module_index,drop=FALSE] + sqrt(1-module_rho)*E
  X <- sim_standardize_columns(X)
  colnames(X) <- sprintf("PROT_%04d",seq_len(P))

  # Remove the age and intercept directions, then diagonalize the smaller
  # protein-by-protein Gram matrix to obtain the participant kernel basis.
  Xres <- qr.resid(qrC,X)
  XtX <- sim_symm(crossprod(Xres)/P)
  ee <- eigen(XtX,symmetric=TRUE)
  tol <- max(ee$values,0)*max(dim(Xres))*.Machine$double.eps
  keep <- is.finite(ee$values) & ee$values>max(tol,1e-12)
  lambda_raw <- as.numeric(ee$values[keep])
  V <- ee$vectors[,keep,drop=FALSE]
  if (!length(lambda_raw)) stop("Synthetic protein matrix has zero projected rank")

  U <- Xres %*% V
  U <- sweep(U,2,sqrt(P*lambda_raw),"/")
  ortho_err <- max(abs(crossprod(U)-diag(ncol(U))))
  if (!is.finite(ortho_err) || ortho_err>1e-6) stop("Synthetic spectral basis is not orthonormal; error=",ortho_err)

  # Match the paper's normalization: projected full-proteome kernel trace = N-q.
  kernel_scale_factor <- n_eff/sum(lambda_raw)
  lambda <- lambda_raw*kernel_scale_factor
  n_perp <- n_eff-length(lambda)
  if (n_perp<0) stop("Negative n_perp")

  list(
    geometry_id=geometry_id,
    seed=as.integer(seed),
    N=N,
    P=P,
    module_count=module_count,
    module_rho=module_rho,
    age=age,
    C=C,
    qrC=qrC,
    X=X,
    U=U,
    lambda=lambda,
    lambda_raw=lambda_raw,
    n_eff=n_eff,
    n_perp=n_perp,
    rank=length(lambda),
    kernel_scale_factor=kernel_scale_factor,
    kernel_trace=sum(lambda)/n_eff,
    module_index=module_index,
    orthonormality_error=ortho_err,
    definition="Synthetic correlated proteins; full projected kernel normalized to trace N-rank(C)"
  )
}

sim_make_model_input <- function(geom,Y,traits,liability_scales=NULL,code="SIM") {
  Y <- as.matrix(Y)
  if (nrow(Y)!=geom$N) stop("Y and geometry have different N")
  if (ncol(Y)!=length(traits)) stop("Trait name mismatch")
  colnames(Y) <- traits
  Yres <- qr.resid(geom$qrC,Y)
  Z <- crossprod(geom$U,Yres)
  Yperp <- sim_symm(crossprod(Yres)-crossprod(Z))
  out <- list(
    Z=Z,
    Yperp=Yperp,
    lambda=as.numeric(geom$lambda),
    n_perp=as.integer(geom$n_perp),
    A_removed=matrix(numeric(0),nrow=length(geom$lambda),ncol=0L),
    Q_fixed=matrix(numeric(0),nrow=length(geom$lambda),ncol=0L),
    metadata=list(
      code=code,
      model_type=if(length(traits)==2L) "bivariate" else "trivariate",
      traits=traits,
      k=0L,
      mode="full",
      n=geom$N,
      kernel_trace_remainder=sum(geom$lambda)/geom$n_eff,
      geometry_id=geom$geometry_id,
      liability_scales=liability_scales
    )
  )
  out
}

sim_kernel_random_effect <- function(geom,theta,seed=NULL) {
  if (!is.null(seed)) set.seed(seed)
  theta <- as.numeric(theta)
  if (!is.finite(theta) || theta<0) stop("theta must be non-negative")
  if (theta==0) return(rep(0,geom$N))
  z <- rnorm(length(geom$lambda))
  as.numeric(geom$U %*% (sqrt(theta*geom$lambda)*z))
}

sim_kernel_random_effect_multi <- function(geom,Sigma_P,seed=NULL) {
  if (!is.null(seed)) set.seed(seed)
  S <- sim_symm(Sigma_P)
  ee <- eigen(S,symmetric=TRUE)
  if (min(ee$values) < -1e-10) stop("Sigma_P must be PSD for simulation")
  vals <- pmax(ee$values,0)
  A <- ee$vectors %*% diag(sqrt(vals),nrow=length(vals))
  Z0 <- matrix(rnorm(length(geom$lambda)*nrow(S)),nrow=length(geom$lambda),ncol=nrow(S))
  Zp <- Z0 %*% t(A)
  Zp <- sweep(Zp,1,sqrt(geom$lambda),"*")
  geom$U %*% Zp
}

sim_residual_random_effect <- function(geom,Sigma_E,seed=NULL) {
  if (!is.null(seed)) set.seed(seed)
  S <- sim_symm(Sigma_E)
  R <- tryCatch(chol(S),error=function(e)NULL)
  if (is.null(R)) stop("Sigma_E must be positive definite")
  Z <- matrix(rnorm(geom$N*nrow(S)),geom$N,nrow(S)) %*% R
  qr.resid(geom$qrC,Z)
}

sim_sparse_score <- function(geom,target_variance,n_causal,seed=NULL) {
  if (!is.null(seed)) set.seed(seed)
  n_causal <- as.integer(n_causal)
  if (n_causal<1L || n_causal>geom$P) stop("Invalid n_causal")
  b <- numeric(geom$P)
  jj <- sample.int(geom$P,n_causal)
  b[jj] <- rnorm(n_causal,sd=1/sqrt(n_causal))
  g <- as.numeric(qr.resid(geom$qrC,geom$X%*%b))
  vg <- var(g)
  if (!is.finite(vg) || vg<=0) stop("Sparse score has zero variance")
  g <- g*sqrt(target_variance/vg)
  list(score=g,beta=b,causal=jj)
}

sim_calibrate_age_threshold <- function(age,gamma,K0) {
  f <- function(T) mean(pnorm(gamma*age-T))-K0
  uniroot(f,c(-20,20),tol=1e-12)$root
}

sim_age_linear_traits <- function(R,age,gamma,K0) {
  T <- sim_calibrate_age_threshold(age,gamma,K0)
  event_age <- (T-R)/gamma
  list(
    C0=as.integer(event_age<=age),
    C5=as.integer(event_age<=age+5),
    C10=as.integer(event_age<=age+10),
    event_age=event_age,T=T,gamma=gamma
  )
}

sim_scale_row <- function(scales,interval="0-10 years",liability_model="age_linear") {
  zall <- as.data.table(scales)

  # IMPORTANT: do not refer to the formal arguments `interval` and
  # `liability_model` directly inside data.table i.  data.table resolves column
  # names before variables from the calling environment, so both RHS symbols can
  # otherwise resolve to the columns themselves (interval == interval, etc.),
  # silently selecting every row.  Copy the targets to uniquely named locals.
  interval_target <- as.character(interval)[1]
  liability_model_target <- as.character(liability_model)[1]
  keep <- as.character(zall[["interval"]]) == interval_target &
          as.character(zall[["liability_model"]]) == liability_model_target
  z <- zall[which(keep)]

  ok <- nrow(z)==1L && isTRUE(as.logical(z$scale_valid[1])) &&
    is.finite(as.numeric(z$scale[1])) && as.numeric(z$scale[1])>0
  if (!ok) {
    detail <- if (nrow(z)) paste(capture.output(print(z)),collapse=" | ") else "no matching row"
    stop("Missing valid liability scale for ",interval_target," / ",liability_model_target,
         ". Matching scale row: ",detail)
  }
  z[1]
}

sim_univariate_spectral_fit <- function(y_res,U,lambda,n_eff,maxit=800L) {
  y_res <- as.numeric(y_res); U <- as.matrix(U); lambda <- as.numeric(lambda)
  z <- as.numeric(crossprod(U,y_res))
  y_perp_ss <- max(sum(y_res^2)-sum(z^2),0)
  n_perp <- n_eff-length(lambda)
  if (n_perp<0) stop("Negative univariate n_perp")
  vy <- max(sum(y_res^2)/max(n_eff,1),1e-8)
  nll <- function(par) {
    Vg <- exp(par[1]); Ve <- exp(par[2]); d <- Ve+lambda*Vg
    if (any(!is.finite(d)) || any(d<=0) || !is.finite(Ve) || Ve<=0) return(1e100)
    .5*(sum(log(d)+z^2/d)+n_perp*log(Ve)+y_perp_ss/Ve+n_eff*log(2*pi))
  }
  starts <- rbind(log(c(vy*.05,vy*.95)),log(c(vy*.20,vy*.80)),log(c(vy*.50,vy*.50)))
  fits <- lapply(seq_len(nrow(starts)),function(i) tryCatch(
    optim(starts[i,],nll,method="BFGS",control=list(maxit=maxit)),error=function(e)e))
  vals <- vapply(fits,function(f) if(inherits(f,"error")) Inf else f$value,numeric(1))
  if (!any(is.finite(vals))) stop("All univariate REML starts failed")
  f <- fits[[which.min(vals)]]
  Vg <- exp(f$par[1]); Ve <- exp(f$par[2]); kt <- sum(lambda)/n_eff
  list(Vg=Vg,Ve=Ve,kernel_trace=kt,
       h2_obs_trace=(Vg*kt)/(Vg*kt+Ve),
       h2_obs_coefficient=Vg/(Vg+Ve),
       nll=f$value,convergence=f$convergence)
}

# Canonical univariate unbounded low-rank REML. The protein/kernel coefficient
# Vg may be negative, while the residual variance and every total spectral
# variance remain positive. This removes the non-negative component boundary
# without permitting an invalid covariance model.
sim_univariate_spectral_fit_unconstrained <- function(y_res,U,lambda,n_eff,maxit=800L) {
  if (!exists("fit_univariate_unbounded_lowrank_reml",mode="function",inherits=TRUE))
    stop("Source model/unbounded_univariate_lowrank_reml.R before simulation helpers use the canonical univariate estimator")
  fit_univariate_unbounded_lowrank_reml(y_res,U,lambda,n_eff,maxit=maxit)
}

sim_fit_univariate_full <- function(y,geom,maxit=800L) {
  yr <- qr.resid(geom$qrC,as.numeric(y))
  sim_univariate_spectral_fit(yr,geom$U,geom$lambda,geom$n_eff,maxit=maxit)
}

sim_fit_univariate_full_unconstrained <- function(y,geom,maxit=800L) {
  yr <- qr.resid(geom$qrC,as.numeric(y))
  sim_univariate_spectral_fit_unconstrained(yr,geom$U,geom$lambda,geom$n_eff,maxit=maxit)
}

sim_selected_spectral <- function(geom,eligible) {
  ii <- which(eligible)
  if (length(ii)<100L) stop("Selected risk set too small")
  C <- geom$C[ii,,drop=FALSE]
  qrC <- qr(C)
  Xr <- qr.resid(qrC,geom$X[ii,,drop=FALSE])
  # Keep the full-cohort kernel normalization. This isolates sample selection
  # from arbitrary re-normalization of the protein kernel.
  XtX <- sim_symm(crossprod(Xr)*(geom$kernel_scale_factor/geom$P))
  ee <- eigen(XtX,symmetric=TRUE)
  tol <- max(ee$values,0)*max(dim(Xr))*.Machine$double.eps
  keep <- is.finite(ee$values) & ee$values>max(tol,1e-12)
  lam <- as.numeric(ee$values[keep]); V <- ee$vectors[,keep,drop=FALSE]
  if (!length(lam)) stop("Selected protein kernel has zero rank")
  U <- Xr %*% V
  U <- sweep(U,2,sqrt(lam/(geom$kernel_scale_factor/geom$P)),"/")
  ortho_err <- max(abs(crossprod(U)-diag(ncol(U))))
  if (!is.finite(ortho_err) || ortho_err>1e-6) stop("Selected spectral basis is not orthonormal")
  n_eff <- length(ii)-qrC$rank
  list(index=ii,qrC=qrC,U=U,lambda=lam,n_eff=n_eff,n_perp=n_eff-length(lam),kernel_trace=sum(lam)/n_eff)
}

sim_fit_univariate_selected <- function(y,eligible,geom,maxit=800L) {
  sp <- sim_selected_spectral(geom,eligible)
  yr <- qr.resid(sp$qrC,as.numeric(y[sp$index]))
  f <- sim_univariate_spectral_fit(yr,sp$U,sp$lambda,sp$n_eff,maxit=maxit)
  f$n_analyzed <- length(sp$index); f$n_cases <- sum(y[sp$index]); f$sample_fraction <- mean(y[sp$index])
  f
}

sim_fit_univariate_selected_unconstrained <- function(y,eligible,geom,maxit=800L) {
  sp <- sim_selected_spectral(geom,eligible)
  yr <- qr.resid(sp$qrC,as.numeric(y[sp$index]))
  f <- sim_univariate_spectral_fit_unconstrained(yr,sp$U,sp$lambda,sp$n_eff,maxit=maxit)
  f$n_analyzed <- length(sp$index); f$n_cases <- sum(y[sp$index]); f$sample_fraction <- mean(y[sp$index])
  f
}

sim_component_pdv <- function(fit,input,contrast,scale) {
  c <- as.numeric(contrast)
  Sp <- sim_symm(fit$Sigma_P); Se <- sim_symm(fit$Sigma_E)
  kt <- as.numeric(input$metadata$kernel_trace_remainder %||% (sum(input$lambda)/(length(input$lambda)+input$n_perp)))
  vp <- kt*as.numeric(t(c)%*%Sp%*%c)
  ve <- as.numeric(t(c)%*%Se%*%c)
  den <- vp+ve
  obs <- if(is.finite(den) && den>0) vp/den else NA_real_
  list(vp=vp,ve=ve,pdv_observed=obs,pdv_liability=scale*obs,kernel_trace=kt)
}

sim_selection_diagnostics <- function(G,E,eligible) {
  ii <- which(eligible)
  data.table(
    n_selected=length(ii),
    cov_GE_full=cov(G,E),cor_GE_full=cor(G,E),
    var_G_full=var(G),var_E_full=var(E),
    cov_GE_selected=cov(G[ii],E[ii]),cor_GE_selected=cor(G[ii],E[ii]),
    var_G_selected=var(G[ii]),var_E_selected=var(E[ii]),
    pdv_selected_no_cov=var(G[ii])/(var(G[ii])+var(E[ii])),
    pdv_selected_total=var(G[ii])/var(G[ii]+E[ii])
  )
}

sim_gaussian_spectral_input <- function(geom,Sigma_P,Sigma_E,traits,seed,code="SIM_RP") {
  set.seed(seed)
  Sp <- sim_symm(Sigma_P); Se <- sim_symm(Sigma_E)
  if (!all(dim(Sp)==dim(Se)) || nrow(Sp)!=length(traits)) stop("Gaussian covariance dimensions mismatch")
  r <- length(geom$lambda); m <- nrow(Sp)
  Z <- matrix(NA_real_,r,m)
  for (j in seq_len(r)) {
    S <- sim_symm(Se+geom$lambda[j]*Sp)
    R <- tryCatch(chol(S),error=function(e)NULL)
    if (is.null(R)) stop("Invalid total Gaussian covariance at eigenvalue ",j)
    Z[j,] <- as.numeric(rnorm(m)%*%R)
  }
  Ep <- matrix(rnorm(geom$n_perp*m),geom$n_perp,m)%*%chol(Se)
  Yperp <- crossprod(Ep)
  colnames(Z) <- traits; dimnames(Yperp) <- list(traits,traits)
  list(
    Z=Z,Yperp=sim_symm(Yperp),lambda=geom$lambda,n_perp=geom$n_perp,
    A_removed=matrix(numeric(0),r,0L),Q_fixed=matrix(numeric(0),r,0L),
    metadata=list(code=code,model_type="trivariate",traits=traits,k=0L,mode="full",
                  n=geom$N,kernel_trace_remainder=sum(geom$lambda)/geom$n_eff,
                  geometry_id=geom$geometry_id,truth_Sigma_P=Sp,truth_Sigma_E=Se)
  )
}

sim_empirical_threshold <- function(score,fraction) {
  if (!is.finite(fraction) || fraction<=0 || fraction>=1) stop("fraction must be in (0,1)")
  as.numeric(quantile(score,probs=1-fraction,type=8,names=FALSE))
}

sim_nested_binary_rp <- function(geom,pdv_early,pdv_late,rp_true,residual_r,K0,p_early_cond,p_late_cond,gamma,seed) {
  set.seed(seed)
  Sp <- matrix(c(pdv_early,rp_true*sqrt(pdv_early*pdv_late),
                 rp_true*sqrt(pdv_early*pdv_late),pdv_late),2,2,byrow=TRUE)
  re1 <- 1-pdv_early; re2 <- 1-pdv_late
  Se <- matrix(c(re1,residual_r*sqrt(re1*re2),residual_r*sqrt(re1*re2),re2),2,2,byrow=TRUE)
  G <- sim_kernel_random_effect_multi(geom,Sp,seed=seed+11L)
  E <- sim_residual_random_effect(geom,Se,seed=seed+23L)
  E0 <- as.numeric(sim_residual_random_effect(geom,matrix(re1,1,1),seed=seed+37L))

  L0 <- G[,1]+E0+gamma*geom$age
  T0 <- sim_empirical_threshold(L0,K0)
  C0 <- as.integer(L0>=T0)

  risk1 <- C0==0L
  L1 <- G[,1]+E[,1]+gamma*(geom$age+2.5)
  T1 <- sim_empirical_threshold(L1[risk1],p_early_cond)
  D1 <- integer(geom$N); D1[risk1] <- as.integer(L1[risk1]>=T1)

  risk2 <- C0==0L & D1==0L
  L2 <- G[,2]+E[,2]+gamma*(geom$age+7.5)
  T2 <- sim_empirical_threshold(L2[risk2],p_late_cond)
  D2 <- integer(geom$N); D2[risk2] <- as.integer(L2[risk2]>=T2)

  C5 <- pmax(C0,D1); C10 <- pmax(C5,D2)
  list(C0=C0,C5=C5,C10=C10,D1=D1,D2=D2,G=G,E=E,
       thresholds=c(T0=T0,T1=T1,T2=T2),
       realized_rP=cor(G[,1],G[,2]),
       n_prevalent=sum(C0),n_early=sum(D1),n_late=sum(D2))
}

sim_required_n_from_mcse <- function(sd_value,target_mcse,current_n,min_n=1L,max_n=2000L) {
  if (!is.finite(sd_value) || sd_value<0 || !is.finite(target_mcse) || target_mcse<=0) return(as.integer(max(min_n,current_n)))
  req <- ceiling((sd_value/target_mcse)^2)
  as.integer(min(max_n,max(min_n,current_n,req)))
}
