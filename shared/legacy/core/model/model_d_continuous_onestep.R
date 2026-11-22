# One-step unbounded half-window correlation for continuous-time random regression.
ct_onestep_symm <- function(x) (as.matrix(x)+t(as.matrix(x)))/2

ct_onestep_sym_basis <- function(K) {
  out <- list(); z <- 1L
  for(i in seq_len(K)) for(j in seq_len(i)) {
    M <- matrix(0,K,K); M[i,j] <- 1; M[j,i] <- 1
    if(i==j) M[i,j] <- 1
    out[[z]] <- M; z <- z+1L
  }
  out
}

ct_onestep_information_inverse <- function(I, rel_tol=1e-10) {
  I <- ct_onestep_symm(I); dd <- diag(I)
  if(any(!is.finite(dd)) || any(dd<=0))
    return(list(ok=FALSE,error="non-positive information diagonal"))
  d <- sqrt(dd); C <- sweep(sweep(I,1,d,"/"),2,d,"/")
  ee <- tryCatch(eigen(ct_onestep_symm(C),symmetric=TRUE),error=function(e)NULL)
  if(is.null(ee) || any(!is.finite(ee$values)))
    return(list(ok=FALSE,error="information eigendecomposition failed"))
  vals <- as.numeric(ee$values); vmax <- max(abs(vals),1); tol <- rel_tol*vmax
  keep <- vals>tol; rank <- sum(keep)
  if(rank<length(vals))
    return(list(ok=FALSE,error=paste0("information rank deficient: ",rank,"/",length(vals)),
                rank=rank,min_scaled_eigen=min(vals),condition=Inf,tolerance=tol))
  Cinv <- ee$vectors%*%diag(1/vals,nrow=length(vals))%*%t(ee$vectors)
  V <- sweep(sweep(Cinv,1,d,"/"),2,d,"/"); V <- ct_onestep_symm(V)
  list(ok=TRUE,vcov=V,rank=rank,min_scaled_eigen=min(vals),max_scaled_eigen=max(vals),
       condition=max(vals)/min(vals),tolerance=tol)
}

ct_onestep_r_from_omega <- function(Omega) {
  O <- ct_onestep_symm(Omega); a <- O[1,1]; b <- O[1,2]; d <- O[2,2]
  ve <- a-b+.25*d; vl <- a+b+.25*d; cv <- a-.25*d
  r <- if(is.finite(ve)&&is.finite(vl)&&ve>0&&vl>0) cv/sqrt(ve*vl) else NA_real_
  list(r=r,V_early=ve,V_late=vl,Cov=cv)
}


ct_onestep_alpha_from_omega <- function(Omega) {
  x <- ct_onestep_r_from_omega(Omega)
  alpha <- if(is.finite(x$V_early) && x$V_early>0 && is.finite(x$Cov)) x$Cov/x$V_early else NA_real_
  list(alpha=alpha,V_early=x$V_early,V_late=x$V_late,Cov=x$Cov)
}

ct_onestep_alpha_gradient <- function(Omega, qres) {
  x <- ct_onestep_alpha_from_omega(Omega)
  if(!is.finite(x$alpha)) stop("continuous alpha gradient requires positive early-window component variance")
  ve <- x$V_early; cv <- x$Cov
  dc <- c(1,0,-.25); dve <- c(1,-1,.25)
  go <- dc/ve - cv*dve/(ve^2)
  c(go,rep(0,qres))
}

ct_onestep_psd_halfwindow_geometry <- function(Omega, tol=1e-10) {
  x <- ct_onestep_r_from_omega(Omega)
  if(!is.finite(x$V_early) || !is.finite(x$V_late) || x$V_early<=0 || x$V_late<0 || !is.finite(x$Cov))
    return(list(ok=FALSE))
  aligned_late <- x$Cov^2/x$V_early
  orthogonal_late <- x$V_late-aligned_late
  if(is.finite(orthogonal_late) && orthogonal_late<0 && orthogonal_late>=-tol) orthogonal_late <- 0
  ok <- is.finite(aligned_late) && aligned_late>=0 && is.finite(orthogonal_late) && orthogonal_late>=0
  if(!ok) return(list(ok=FALSE,V_early=x$V_early,V_late=x$V_late,Cov=x$Cov,r=x$r))
  aligned_change <- aligned_late-x$V_early
  total_change <- x$V_late-x$V_early
  list(ok=TRUE,V_early=x$V_early,V_late=x$V_late,Cov=x$Cov,r=x$r,
       alpha=x$Cov/x$V_early,aligned_late=aligned_late,orthogonal_late=orthogonal_late,
       aligned_change=aligned_change,total_change=total_change,
       identity_error=(aligned_change+orthogonal_late)-total_change)
}

ct_onestep_time_score_test <- function(suff,B,null_fit,preferred_method=c("Fisher","AI"),
                                       factor_floor=1e-12,information_rel_tol=1e-10) {
  preferred_method <- match.arg(preferred_method)
  if(is.null(null_fit) || !is.finite(null_fit$sigma0_sq) || null_fit$sigma0_sq<=0 || is.null(null_fit$Sigma_e))
    return(list(ok=FALSE,failure_reason="stable continuous null fit unavailable"))
  E0 <- ct_onestep_symm(null_fit$Sigma_e); K <- nrow(E0); qres <- K*(K+1L)/2L
  O0 <- matrix(c(null_fit$sigma0_sq,0,0,0),2,2)
  g <- tryCatch(ct_onestep_raw_gradient(suff,B,O0,E0,factor_floor),error=function(e)e)
  if(inherits(g,"error")) return(list(ok=FALSE,failure_reason=conditionMessage(g)))
  tested <- 2:3
  nuisance <- c(1L,4:length(g))
  methods <- unique(c(preferred_method,if(preferred_method=="Fisher")"AI" else "Fisher"))
  errors <- character()
  for(method in methods) {
    I <- tryCatch(ct_onestep_raw_information(suff,B,O0,E0,method,factor_floor),error=function(e)e)
    if(inherits(I,"error")){errors<-c(errors,paste0(method,": ",conditionMessage(I)));next}
    Inn <- I[nuisance,nuisance,drop=FALSE]
    invN <- ct_onestep_information_inverse(Inn,information_rel_tol)
    if(!isTRUE(invN$ok)){errors<-c(errors,paste0(method,": nuisance ",invN$error));next}
    Itn <- I[tested,nuisance,drop=FALSE]
    Ieff <- ct_onestep_symm(I[tested,tested,drop=FALSE]-Itn%*%invN$vcov%*%t(Itn))
    invE <- ct_onestep_information_inverse(Ieff,information_rel_tol)
    if(!isTRUE(invE$ok)){errors<-c(errors,paste0(method,": efficient ",invE$error));next}
    geff <- as.numeric(g[tested]-Itn%*%invN$vcov%*%g[nuisance])
    Q <- as.numeric(t(geff)%*%invE$vcov%*%geff)
    if(!is.finite(Q) || Q< -1e-8){errors<-c(errors,paste0(method,": invalid score quadratic"));next}
    Q <- max(Q,0)
    return(list(ok=TRUE,method=method,Q=Q,df=2L,p=pchisq(Q,df=2,lower.tail=FALSE),
                efficient_score=geff,efficient_information=Ieff,
                nuisance_score_norm=sqrt(sum(g[nuisance]^2)),
                information_condition=invE$condition,failure_reason=""))
  }
  list(ok=FALSE,failure_reason=paste(errors,collapse="; "))
}

ct_onestep_r_gradient <- function(Omega, qres) {
  x <- ct_onestep_r_from_omega(Omega)
  if(!is.finite(x$r)) stop("continuous r gradient requires positive half-window component variances")
  O <- ct_onestep_symm(Omega); a <- O[1,1]; b <- O[1,2]; d <- O[2,2]
  ve <- x$V_early; vl <- x$V_late; cv <- x$Cov; den <- sqrt(ve*vl)
  dc <- c(1,0,-.25); dve <- c(1,-1,.25); dvl <- c(1,1,.25)
  go <- (dc - .5*cv*(dve/ve+dvl/vl))/den
  c(go,rep(0,qres))
}

ct_onestep_raw_gradient <- function(suff,B,Omega,Sigma_e,factor_floor=1e-12) {
  O <- ct_onestep_symm(Omega); E <- ct_onestep_symm(Sigma_e); K <- nrow(E)
  HB <- ct_onestep_sym_basis(2L); EB <- ct_onestep_sym_basis(K); qres <- length(EB)
  Sp <- ct_onestep_symm(B%*%O%*%t(B)); g <- numeric(3L+qres)
  for(j in seq_along(suff$lambda)) {
    lam <- suff$lambda[j]; A <- ct_onestep_symm(E+lam*Sp)
    Ai <- tryCatch(solve(A),error=function(e)NULL)
    if(is.null(Ai) || any(!is.finite(Ai))) stop("singular total covariance at spectral direction ",j)
    if(min(eigen(A,symmetric=TRUE,only.values=TRUE)$values)<=factor_floor)
      stop("invalid total covariance at spectral direction ",j)
    z <- as.numeric(suff$Z[j,]); q <- as.numeric(Ai%*%z)
    G <- .5*(Ai-tcrossprod(q))
    for(a in 1:3) g[a] <- g[a] + sum(G*(lam*B%*%HB[[a]]%*%t(B)))
    for(a in seq_len(qres)) g[3L+a] <- g[3L+a] + sum(G*EB[[a]])
  }
  Ei <- tryCatch(solve(E),error=function(e)NULL)
  if(is.null(Ei) || any(!is.finite(Ei))) stop("residual covariance is singular")
  GE <- .5*(suff$n_perp*Ei-Ei%*%suff$Yperp%*%Ei)
  for(a in seq_len(qres)) g[3L+a] <- g[3L+a] + sum(GE*EB[[a]])
  g
}

ct_onestep_raw_information <- function(suff,B,Omega,Sigma_e,method=c("Fisher","AI"),factor_floor=1e-12) {
  method <- match.arg(method); O <- ct_onestep_symm(Omega); E <- ct_onestep_symm(Sigma_e); K <- nrow(E)
  HB <- ct_onestep_sym_basis(2L); EB <- ct_onestep_sym_basis(K); qres <- length(EB); p <- 3L+qres
  Sp <- ct_onestep_symm(B%*%O%*%t(B)); I <- matrix(0,p,p)
  for(j in seq_along(suff$lambda)) {
    lam <- suff$lambda[j]; A <- ct_onestep_symm(E+lam*Sp); Ai <- tryCatch(solve(A),error=function(e)NULL)
    if(is.null(Ai) || any(!is.finite(Ai))) stop("singular total covariance at spectral direction ",j)
    if(min(eigen(A,symmetric=TRUE,only.values=TRUE)$values)<=factor_floor)
      stop("invalid total covariance at spectral direction ",j)
    D <- c(lapply(HB,function(H) lam*B%*%H%*%t(B)),EB)
    if(method=="Fisher") {
      AD <- lapply(D,function(M) Ai%*%M)
      for(a in seq_len(p)) for(b in a:p) {
        v <- .5*sum(diag(AD[[a]]%*%AD[[b]])); I[a,b] <- I[a,b]+v; if(a!=b) I[b,a] <- I[b,a]+v
      }
    } else {
      z <- as.numeric(suff$Z[j,]); q <- as.numeric(Ai%*%z)
      H <- do.call(cbind,lapply(D,function(M) as.numeric(M%*%q)))
      I <- I + .5*crossprod(H,Ai%*%H)
    }
  }
  Ei <- tryCatch(solve(E),error=function(e)NULL); if(is.null(Ei)) stop("residual covariance is singular")
  if(method=="Fisher") {
    AD <- lapply(EB,function(M) Ei%*%M)
    if(suff$n_perp>0) for(a in seq_len(qres)) for(b in a:qres) {
      v <- .5*suff$n_perp*sum(diag(AD[[a]]%*%AD[[b]])); aa <- 3L+a; bb <- 3L+b
      I[aa,bb] <- I[aa,bb]+v; if(aa!=bb) I[bb,aa] <- I[bb,aa]+v
    }
  } else {
    Wperp <- Ei%*%suff$Yperp%*%Ei
    for(a in seq_len(qres)) for(b in a:qres) {
      v <- .5*sum(diag(EB[[a]]%*%Ei%*%EB[[b]]%*%Wperp)); aa <- 3L+a; bb <- 3L+b
      I[aa,bb] <- I[aa,bb]+v; if(aa!=bb) I[bb,aa] <- I[bb,aa]+v
    }
  }
  ct_onestep_symm(I)
}

ct_onestep_apply_delta <- function(S,delta) {
  B <- ct_onestep_sym_basis(nrow(S)); out <- ct_onestep_symm(S)
  for(j in seq_along(delta)) out <- out + delta[j]*B[[j]]
  ct_onestep_symm(out)
}

model_d_continuous_onestep_r <- function(suff,B,base_fit,ctd_nll_fun,null_fit=NULL,
                                          preferred_method=c("Fisher","AI"),factor_floor=1e-12,
                                          information_rel_tol=1e-10) {
  preferred_method <- match.arg(preferred_method)
  O0 <- ct_onestep_symm(base_fit$Omega_p); E0 <- ct_onestep_symm(base_fit$Sigma_e); K <- nrow(E0); qres <- K*(K+1L)/2L
  if(!all(dim(O0)==c(2L,2L)) || ncol(B)!=2L || nrow(B)!=K) stop("continuous one-step dimension mismatch")
  r0 <- ct_onestep_r_from_omega(O0); if(!is.finite(r0$r)) stop("base continuous fit has invalid half-window r")
  a0 <- ct_onestep_alpha_from_omega(O0); if(!is.finite(a0$alpha)) stop("base continuous fit has invalid half-window alpha")
  geom0 <- ct_onestep_psd_halfwindow_geometry(O0)
  base_diag <- ctd_nll_fun(suff,E0,O0,B,TRUE)
  if(!is.finite(base_diag$nll) || !is.finite(base_diag$min_total_factor) || base_diag$min_total_factor<=factor_floor)
    stop("stable continuous base fit is outside total-covariance domain")
  saved_nll <- if(!is.null(base_fit$nll)) as.numeric(base_fit$nll) else NA_real_
  nll_error <- if(is.finite(saved_nll)) base_diag$nll-saved_nll else NA_real_
  if(is.finite(nll_error) && abs(nll_error)>max(1e-5,1e-8*abs(saved_nll)))
    stop("reconstructed stable continuous likelihood does not match saved fit (difference=",format(nll_error,digits=6),")")
  g <- ct_onestep_raw_gradient(suff,B,O0,E0,factor_floor); gr <- ct_onestep_r_gradient(O0,qres); ga <- ct_onestep_alpha_gradient(O0,qres)
  methods <- unique(c(preferred_method,if(preferred_method=="Fisher")"AI" else "Fisher")); chosen <- NULL; errors <- character()
  for(method in methods) {
    Ii <- tryCatch(ct_onestep_raw_information(suff,B,O0,E0,method,factor_floor),error=function(e)e)
    if(inherits(Ii,"error")){errors<-c(errors,paste0(method,": ",conditionMessage(Ii)));next}
    inv <- ct_onestep_information_inverse(Ii,information_rel_tol)
    if(!isTRUE(inv$ok)){errors<-c(errors,paste0(method,": ",inv$error));next}
    chosen <- list(method=method,I=Ii,inv=inv);break
  }
  if(is.null(chosen)) return(list(point_ok=FALSE,se_ok=FALSE,r_base=r0$r,r_onestep=NA_real_,r_se=NA_real_,failure_reason=paste(errors,collapse="; "),base_nll=base_diag$nll))
  V <- chosen$inv$vcov; delta <- -as.numeric(V%*%g); correction <- sum(gr*delta); r1 <- r0$r+correction
  varr <- as.numeric(t(gr)%*%V%*%gr); ser <- if(is.finite(varr)&&varr>0)sqrt(varr)else NA_real_; seok <- is.finite(r1)&&is.finite(ser)&&ser>0
  alpha_correction <- sum(ga*delta); alpha1 <- a0$alpha+alpha_correction
  vara <- as.numeric(t(ga)%*%V%*%ga); sea <- if(is.finite(vara)&&vara>0)sqrt(vara)else NA_real_; alpha_seok <- is.finite(alpha1)&&is.finite(sea)&&sea>0
  z_alpha1 <- if(alpha_seok)(alpha1-1)/sea else NA_real_
  p_alpha_atten <- if(is.finite(z_alpha1))pnorm(z_alpha1)else NA_real_
  time_score <- ct_onestep_time_score_test(suff,B,null_fit,preferred_method,factor_floor,information_rel_tol)
  O1 <- ct_onestep_apply_delta(O0,delta[1:3]); E1 <- ct_onestep_apply_delta(E0,delta[3+seq_len(qres)])
  rex <- ct_onestep_r_from_omega(O1)$r; dg1 <- tryCatch(ctd_nll_fun(suff,E1,O1,B,TRUE),error=function(e)NULL)
  z0 <- if(seok)r1/ser else NA_real_; z1 <- if(seok)(r1-1)/ser else NA_real_; scoreq <- as.numeric(t(g)%*%V%*%g)
  setheta <- sqrt(pmax(diag(V),0)); stepz <- abs(delta)/pmax(setheta,.Machine$double.xmin)
  list(point_ok=is.finite(r1),se_ok=seok,method=chosen$method,r_base=r0$r,r_onestep=r1,r_correction=correction,r_se=ser,
       r_CI_low=if(seok)r1-1.96*ser else NA_real_,r_CI_high=if(seok)r1+1.96*ser else NA_real_,
       z_r_equal_0=z0,p_r_equal_0=if(is.finite(z0))2*pnorm(-abs(z0))else NA_real_,
       z_r_equal_1=z1,p_r_equal_1=if(is.finite(z1))2*pnorm(-abs(z1))else NA_real_,
       alpha_base_psd=a0$alpha,alpha_onestep=alpha1,alpha_correction=alpha_correction,alpha_se=sea,
       alpha_se_ok=alpha_seok,z_alpha_equal_1=z_alpha1,p_alpha_attenuation=p_alpha_atten,
       time_score_ok=isTRUE(time_score$ok),time_score_method=if(isTRUE(time_score$ok))time_score$method else NA_character_,
       time_score_Q=if(isTRUE(time_score$ok))time_score$Q else NA_real_,time_score_df=if(isTRUE(time_score$ok))time_score$df else NA_integer_,
       p_time_score=if(isTRUE(time_score$ok))time_score$p else NA_real_,time_score_failure_reason=if(isTRUE(time_score$ok))"" else time_score$failure_reason,
       geometry_ok=isTRUE(geom0$ok),PDV_early_psd=if(isTRUE(geom0$ok))geom0$V_early else NA_real_,
       PDV_late_psd=if(isTRUE(geom0$ok))geom0$V_late else NA_real_,PDV_cov_early_late_psd=if(isTRUE(geom0$ok))geom0$Cov else NA_real_,
       PDV_aligned_late_psd=if(isTRUE(geom0$ok))geom0$aligned_late else NA_real_,PDV_orthogonal_late_psd=if(isTRUE(geom0$ok))geom0$orthogonal_late else NA_real_,
       PDV_aligned_change_psd=if(isTRUE(geom0$ok))geom0$aligned_change else NA_real_,PDV_total_change_psd=if(isTRUE(geom0$ok))geom0$total_change else NA_real_,
       geometry_identity_error=if(isTRUE(geom0$ok))geom0$identity_error else NA_real_,
       estimate_outside_unit_interval=if(is.finite(r1))abs(r1)>1 else NA,
       raw_nll_gradient=g,raw_information=chosen$I,vcov=V,delta=delta,
       information_rank=chosen$inv$rank,information_condition=chosen$inv$condition,information_min_scaled_eigen=chosen$inv$min_scaled_eigen,
       score_quadratic=scoreq,score_norm=sqrt(max(scoreq,0)),max_parameter_step_z=max(stepz[is.finite(stepz)]),
       r_correction_se_units=if(seok)abs(correction)/ser else NA_real_,base_nll=base_diag$nll,saved_base_nll=saved_nll,base_nll_error=nll_error,
       base_min_total_factor=base_diag$min_total_factor,base_min_eig_component=base_diag$min_eig_component,
       exact_updated_r=rex,exact_updated_Omega=O1,exact_updated_Sigma_e=E1,
       exact_updated_min_total_factor=if(is.null(dg1))NA_real_ else dg1$min_total_factor,
       exact_updated_nll=if(is.null(dg1))NA_real_ else dg1$nll,
       exact_updated_global_covariance_valid=!is.null(dg1)&&is.finite(dg1$nll)&&dg1$min_total_factor>factor_floor,
       failure_reason=if(is.finite(r1))"" else "non-finite one-step scalar estimate")
}

model_d_continuous_onestep_summary <- function(x) {
  get1 <- function(nm,default=NA){z<-x[[nm]];if(is.null(z)||!length(z))default else z[1]}
  data.frame(estimator="continuous_one_step_unbounded_temporal_v2",information_method=as.character(get1("method",NA_character_)),
    r_point_estimate_ok=isTRUE(get1("point_ok",FALSE)),r_se_ok=isTRUE(get1("se_ok",FALSE)),r_base_psd=as.numeric(get1("r_base",NA_real_)),
    r_onestep=as.numeric(get1("r_onestep",NA_real_)),r_correction=as.numeric(get1("r_correction",NA_real_)),r_se=as.numeric(get1("r_se",NA_real_)),
    r_CI_low=as.numeric(get1("r_CI_low",NA_real_)),r_CI_high=as.numeric(get1("r_CI_high",NA_real_)),z_r_equal_0=as.numeric(get1("z_r_equal_0",NA_real_)),
    p_r_equal_0=as.numeric(get1("p_r_equal_0",NA_real_)),z_r_equal_1=as.numeric(get1("z_r_equal_1",NA_real_)),p_r_equal_1=as.numeric(get1("p_r_equal_1",NA_real_)),
    alpha_base_psd=as.numeric(get1("alpha_base_psd",NA_real_)),alpha_onestep=as.numeric(get1("alpha_onestep",NA_real_)),
    alpha_correction=as.numeric(get1("alpha_correction",NA_real_)),alpha_se=as.numeric(get1("alpha_se",NA_real_)),
    alpha_se_ok=isTRUE(get1("alpha_se_ok",FALSE)),z_alpha_equal_1=as.numeric(get1("z_alpha_equal_1",NA_real_)),
    p_alpha_attenuation=as.numeric(get1("p_alpha_attenuation",NA_real_)),
    time_score_ok=isTRUE(get1("time_score_ok",FALSE)),time_score_method=as.character(get1("time_score_method",NA_character_)),
    time_score_Q=as.numeric(get1("time_score_Q",NA_real_)),time_score_df=as.integer(get1("time_score_df",NA_integer_)),
    p_time_score=as.numeric(get1("p_time_score",NA_real_)),time_score_failure_reason=as.character(get1("time_score_failure_reason","")),
    geometry_ok=isTRUE(get1("geometry_ok",FALSE)),PDV_early_psd=as.numeric(get1("PDV_early_psd",NA_real_)),
    PDV_late_psd=as.numeric(get1("PDV_late_psd",NA_real_)),PDV_cov_early_late_psd=as.numeric(get1("PDV_cov_early_late_psd",NA_real_)),
    PDV_aligned_late_psd=as.numeric(get1("PDV_aligned_late_psd",NA_real_)),PDV_orthogonal_late_psd=as.numeric(get1("PDV_orthogonal_late_psd",NA_real_)),
    PDV_aligned_change_psd=as.numeric(get1("PDV_aligned_change_psd",NA_real_)),PDV_total_change_psd=as.numeric(get1("PDV_total_change_psd",NA_real_)),
    geometry_identity_error=as.numeric(get1("geometry_identity_error",NA_real_)),
    estimate_outside_unit_interval=as.logical(get1("estimate_outside_unit_interval",NA)),information_rank=as.integer(get1("information_rank",NA_integer_)),
    information_condition=as.numeric(get1("information_condition",NA_real_)),information_min_scaled_eigen=as.numeric(get1("information_min_scaled_eigen",NA_real_)),
    score_quadratic=as.numeric(get1("score_quadratic",NA_real_)),score_norm=as.numeric(get1("score_norm",NA_real_)),max_parameter_step_z=as.numeric(get1("max_parameter_step_z",NA_real_)),
    r_correction_se_units=as.numeric(get1("r_correction_se_units",NA_real_)),base_nll=as.numeric(get1("base_nll",NA_real_)),saved_base_nll=as.numeric(get1("saved_base_nll",NA_real_)),
    base_nll_error=as.numeric(get1("base_nll_error",NA_real_)),base_min_total_factor=as.numeric(get1("base_min_total_factor",NA_real_)),
    base_min_eig_component=as.numeric(get1("base_min_eig_component",NA_real_)),exact_updated_r=as.numeric(get1("exact_updated_r",NA_real_)),
    exact_updated_min_total_factor=as.numeric(get1("exact_updated_min_total_factor",NA_real_)),exact_updated_nll=as.numeric(get1("exact_updated_nll",NA_real_)),
    exact_updated_global_covariance_valid=as.logical(get1("exact_updated_global_covariance_valid",NA)),failure_reason=as.character(get1("failure_reason","")),stringsAsFactors=FALSE)
}
