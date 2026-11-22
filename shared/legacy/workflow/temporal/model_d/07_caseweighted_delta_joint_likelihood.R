#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly=TRUE)
if(length(args)<1L || length(args)>2L)
  stop("Usage: Rscript temporal/model_d/07_caseweighted_delta_joint_likelihood.R config.R [protein|snp|both]")
config_file <- normalizePath(args[1])
modality_arg <- if(length(args)>=2L) tolower(args[2]) else "both"
if(!modality_arg %in% c("protein","snp","both")) stop("MODALITY must be protein, snp, or both")
modalities <- if(modality_arg=="both") c("protein","snp") else modality_arg

e <- new.env(parent=baseenv()); sys.source(config_file,envir=e); cfg <- as.list(e)
this_file <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])
package_root <- dirname(dirname(dirname(dirname(normalizePath(this_file)))))
source(file.path(package_root,"core", "model","lowrank_multivariate_reml.R"))
source(file.path(package_root,"core", "model","liability_scale.R"))
source(file.path(package_root,"core", "model","interval_basis_reml.R"))
source(file.path(package_root,"core", "model","model_d_temporal_inference.R"))

`%||%` <- function(x,y) if(is.null(x)||!length(x)) y else x
symm <- function(x) (as.matrix(x)+t(as.matrix(x)))/2

codes <- unique(as.character(fread(cfg$DISEASE_LIST,header=FALSE,fill=TRUE)[[1]]))
codes <- codes[grepl("^[A-Z][0-9][0-9]$",codes)]
maxit <- as.integer(cfg$TEMPORAL_MODEL_D_INFERENCE_MAXIT %||% 2000L)
cores <- suppressWarnings(as.integer(Sys.getenv("TEMPORAL_DELTA_JOINT_CORES","1")))
if(!is.finite(cores)||cores<1L) cores <- 1L
constraint_tol <- suppressWarnings(as.numeric(Sys.getenv("TEMPORAL_DELTA_JOINT_TOL","1e-6")))
if(!is.finite(constraint_tol)||constraint_tol<=0) constraint_tol <- 1e-6
max_bisect <- suppressWarnings(as.integer(Sys.getenv("TEMPORAL_DELTA_JOINT_BISECT","18")))
if(!is.finite(max_bisect)||max_bisect<8L) max_bisect <- 18L

make_bounds <- function(input, fit){
  Z <- as.matrix(input$Z); m <- ncol(Z); q <- m*(m+1L)/2L
  n_eff <- length(input$lambda)+as.integer(input$n_perp)
  S0 <- symm((as.matrix(input$Yperp)+crossprod(Z))/n_eff)
  Sp0 <- symm(fit$Sigma_P)
  pbound <- max(1,20*max(abs(S0),abs(Sp0),na.rm=TRUE))
  lowerP <- rep(-pbound,q); upperP <- rep(pbound,q)
  lowerE <- upperE <- numeric(q); z <- 1L
  for(i in seq_len(m)) for(j in seq_len(i)){
    if(i==j){lowerE[z] <- -15; upperE[z] <- 3} else {lowerE[z] <- -5; upperE[z] <- 5}
    z <- z+1L
  }
  pscaleP <- rep(max(max(abs(S0)),1e-3),q)
  pscaleE <- numeric(q); z <- 1L
  for(i in seq_len(m)) for(j in seq_len(i)){
    pscaleE[z] <- if(i==j) 1 else sqrt(max(S0[i,i],1e-8)); z <- z+1L
  }
  list(lower=c(lowerP,lowerE),upper=c(upperP,upperE),parscale=c(pscaleP,pscaleE),q=q,m=m,n_eff=n_eff)
}

prepare_one <- function(code,modality){
  d <- file.path(cfg$TEMPORAL_MODEL_D_BROAD_WINDOW_ROOT,modality,code)
  ff <- file.path(d,"fit.rds"); ii <- file.path(d,"model_input_interval_basis.rds")
  tf <- file.path(d,"temporal_inference.tsv"); sf <- file.path(d,"summary.tsv")
  if(!all(file.exists(c(ff,ii,tf,sf)))) return(NULL)
  input <- tryCatch(readRDS(ii),error=function(e)NULL)
  fit <- tryCatch(readRDS(ff),error=function(e)NULL)
  if(is.null(input)||is.null(fit)) return(NULL)
  g <- tryCatch(fread(tf),error=function(e)data.table())
  s <- tryCatch(fread(sf),error=function(e)data.table())
  if(nrow(g)!=1L||nrow(s)!=1L) return(NULL)
  w <- as.numeric(s$n_incident_0to10[1])
  delta0 <- as.numeric(g$delta_late_minus_early[1]); se0 <- as.numeric(g$SE_delta_late_minus_early[1])
  if(!is.finite(w)||w<=0||!is.finite(delta0)) return(NULL)
  model_d_temporal_require(input,fit)
  b <- make_bounds(input,fit)
  par0 <- tryCatch(c(model_d_pack_raw_sym(symm(fit$Sigma_P)),model_d_pack_cov_exact(symm(fit$Sigma_E))),error=function(e)NULL)
  if(is.null(par0)) return(NULL)
  par0 <- pmin(pmax(par0,b$lower),b$upper)
  meta <- input$metadata
  s1 <- .model_d_scale(meta,cfg$TEMPORAL_EARLY_INTERVAL,cfg$PRIMARY_LIABILITY_MODEL)
  s2 <- .model_d_scale(meta,cfg$TEMPORAL_LATE_INTERVAL,cfg$PRIMARY_LIABILITY_MODEL)
  kt <- as.numeric(meta$kernel_trace_remainder)
  if(!is.finite(kt)||kt<=0) kt <- sum(as.numeric(input$lambda))/(length(input$lambda)+input$n_perp)
  delta_from_par <- function(par){
    Sp <- model_d_unpack_raw_sym(par[seq_len(b$q)],b$m)
    Se <- unpack_cov(par[b$q+seq_len(b$q)],b$m)
    vp1 <- kt*Sp[1,1]; vp2 <- kt*Sp[2,2]
    den1 <- vp1+Se[1,1]; den2 <- vp2+Se[2,2]
    if(!all(is.finite(c(vp1,vp2,den1,den2)))||den1<=0||den2<=0) return(NA_real_)
    H1 <- s1*vp1/den1; H2 <- s2*vp2/den2
    if(!all(is.finite(c(H1,H2)))) return(NA_real_)
    H2-H1
  }
  nll_from_par <- function(par){
    Sp <- model_d_unpack_raw_sym(par[seq_len(b$q)],b$m)
    Se <- unpack_cov(par[b$q+seq_len(b$q)],b$m)
    v <- model_d_fullK_nll_from_covariances(input,Sp,Se)
    if(is.finite(v)) v else 1e100
  }
  nll0 <- nll_from_par(par0)
  list(code=code,modality=modality,dir=d,input=input,fit=fit,w=w,
       delta_collected=delta0,se_collected=se0,par0=par0,nll0=nll0,
       bounds=b,delta_from_par=delta_from_par,nll_from_par=nll_from_par)
}

optim_one <- function(ds,lambda,start){
  alpha <- ds$alpha
  fn <- function(par){
    nll <- ds$nll_from_par(par)
    if(!is.finite(nll)||nll>=1e99) return(1e100)
    dd <- ds$delta_from_par(par)
    if(!is.finite(dd)) return(1e100)
    nll + lambda*alpha*dd
  }
  starts <- list(start,ds$par0)
  keys <- vapply(starts,function(x)paste(signif(x,10),collapse="|"),character(1))
  starts <- starts[!duplicated(keys)]
  cand <- list(); meta <- list()
  for(st in starts){
    st <- pmin(pmax(st,ds$bounds$lower),ds$bounds$upper)
    f0 <- fn(st)
    if(is.finite(f0)&&f0<1e99){cand[[length(cand)+1L]] <- st; meta[[length(meta)+1L]] <- list(conv=NA_integer_,optimized=FALSE)}
    oo <- tryCatch(optim(st,fn,method="L-BFGS-B",lower=ds$bounds$lower,upper=ds$bounds$upper,
                         control=list(maxit=maxit,parscale=ds$bounds$parscale,fnscale=ds$bounds$n_eff,
                                      ndeps=rep(1e-5,length(st)))),error=function(e)NULL)
    if(!is.null(oo)){
      fv <- fn(oo$par)
      if(is.finite(fv)&&fv<1e99){cand[[length(cand)+1L]] <- oo$par; meta[[length(meta)+1L]] <- list(conv=as.integer(oo$convergence),optimized=TRUE)}
    }
  }
  if(!length(cand)) return(list(ok=FALSE))
  vals <- vapply(cand,fn,numeric(1)); ib <- which.min(vals); par <- cand[[ib]]; mm <- meta[[ib]]
  nll <- ds$nll_from_par(par); dd <- ds$delta_from_par(par)
  Sp <- model_d_unpack_raw_sym(par[seq_len(ds$bounds$q)],ds$bounds$m)
  Se <- unpack_cov(par[ds$bounds$q+seq_len(ds$bounds$q)],ds$bounds$m)
  dg <- model_d_fullK_nll_from_covariances(ds$input,Sp,Se,TRUE)
  list(ok=is.finite(nll)&&is.finite(dd)&&is.finite(dg$min_total_factor)&&dg$min_total_factor>0,
       par=par,nll=nll,delta=dd,penalized=vals[ib],convergence=mm$conv,
       optimized=mm$optimized,min_total_factor=dg$min_total_factor)
}

evaluate_lambda <- function(dslist,lambda,start_pars){
  idx <- seq_along(dslist)
  worker <- function(i) optim_one(dslist[[i]],lambda,start_pars[[i]])
  rr <- if(cores>1L && .Platform$OS.type!="windows") parallel::mclapply(idx,worker,mc.cores=cores,mc.preschedule=FALSE) else lapply(idx,worker)
  ok <- vapply(rr,function(z)isTRUE(z$ok),logical(1))
  if(!all(ok)) stop("Penalized Model-D optimization failed for ",sum(!ok)," disease(s) at lambda=",format(lambda,digits=6),": ",paste(vapply(dslist[!ok],`[[`,character(1),"code"),collapse=","))
  deltas <- vapply(rr,`[[`,numeric(1),"delta")
  nlls <- vapply(rr,`[[`,numeric(1),"nll")
  pars <- lapply(rr,`[[`,"par")
  conv <- vapply(rr,function(z)isTRUE(z$optimized)&&isTRUE(z$convergence==0L),logical(1))
  list(lambda=lambda,G=sum(vapply(dslist,`[[`,numeric(1),"alpha")*deltas),
       nll=sum(nlls),deltas=deltas,nlls=nlls,pars=pars,converged=conv,raw=rr)
}

nearest_pars <- function(cache,lambda){
  ll <- vapply(cache,`[[`,numeric(1),"lambda")
  cache[[which.min(abs(ll-lambda))]]$pars
}

run_modality <- function(modality){
  message("\nPreparing broad-window Model-D fits for ",modality," ...")
  ds <- Filter(Negate(is.null),lapply(codes,prepare_one,modality=modality))
  if(length(ds)<2L) stop("Too few usable broad-window Model-D fits for ",modality)
  ww <- vapply(ds,`[[`,numeric(1),"w"); alpha <- ww/sum(ww)
  for(i in seq_along(ds)) ds[[i]]$alpha <- alpha[i]
  dcol <- vapply(ds,`[[`,numeric(1),"delta_collected")
  secol <- vapply(ds,`[[`,numeric(1),"se_collected")
  collected_mean <- sum(alpha*dcol)
  approx_se <- if(all(is.finite(secol))) sqrt(sum(alpha^2*secol^2)) else NA_real_
  approx_p <- if(is.finite(approx_se)&&approx_se>0) 2*pnorm(-abs(collected_mean/approx_se)) else NA_real_

  # Refine the unrestricted point locally at lambda=0. This guards the nesting
  # comparison against tiny numerical differences in stored fits.
  starts0 <- lapply(ds,`[[`,"par0")
  ev0 <- evaluate_lambda(ds,0,starts0)
  cache <- list(ev0)
  G0 <- ev0$G
  Vg <- sum(alpha^2*ifelse(is.finite(secol),secol^2,0))
  message(modality,": refined case-weighted delta = ",format(G0,digits=7),
          "; collected = ",format(collected_mean,digits=7),
          "; approximate SE = ",format(approx_se,digits=5))

  if(abs(G0)<=constraint_tol){
    best <- ev0; LRT <- 0; p <- 1; bracket_ok <- TRUE
  } else {
    lam <- if(is.finite(Vg)&&Vg>0) G0/Vg else sign(G0)
    if(!is.finite(lam)||lam==0) lam <- sign(G0)
    # The KKT derivative dG/dlambda is negative locally, so lambda has the
    # same sign as the unconstrained mean delta when targeting G=0.
    ev <- evaluate_lambda(ds,lam,nearest_pars(cache,lam)); cache[[length(cache)+1L]] <- ev
    tries <- 0L
    while(sign(ev$G)==sign(G0) && tries<12L){
      lam <- lam*2
      ev <- evaluate_lambda(ds,lam,nearest_pars(cache,lam)); cache[[length(cache)+1L]] <- ev
      tries <- tries+1L
      message(modality,": bracket expansion lambda=",format(lam,digits=5)," G=",format(ev$G,digits=6))
    }
    bracket_ok <- sign(ev$G)!=sign(G0) || abs(ev$G)<=constraint_tol
    if(!bracket_ok) stop("Could not bracket the case-weighted delta=0 constraint for ",modality)
    left <- ev0; right <- ev
    # Keep endpoints ordered by lambda for stable bisection.
    if(left$lambda>right$lambda){tmp<-left;left<-right;right<-tmp}
    for(it in seq_len(max_bisect)){
      midlam <- (left$lambda+right$lambda)/2
      mid <- evaluate_lambda(ds,midlam,nearest_pars(cache,midlam)); cache[[length(cache)+1L]] <- mid
      message(modality,": bisection ",it," lambda=",format(midlam,digits=6)," G=",format(mid$G,digits=7))
      if(abs(mid$G)<=constraint_tol) break
      if(sign(mid$G)==sign(left$G)) left <- mid else right <- mid
    }
    best <- cache[[which.min(abs(vapply(cache,`[[`,numeric(1),"G")))]]
    LRTraw <- 2*(best$nll-ev0$nll)
    LRT <- if(is.finite(LRTraw)&&LRTraw>=-1e-4) max(0,LRTraw) else NA_real_
    p <- if(is.finite(LRT)) pchisq(LRT,df=1,lower.tail=FALSE) else NA_real_
  }

  codes_used <- vapply(ds,`[[`,character(1),"code")
  detail <- data.table(
    code=codes_used,modality=modality,n_incident_0to10=ww,weight_normalized=alpha,
    delta_collected=dcol,SE_delta_collected=secol,
    delta_refined_unrestricted=ev0$deltas,delta_constrained=best$deltas,
    nll_refined_unrestricted=ev0$nlls,nll_constrained=best$nlls,
    unrestricted_optimizer_converged=ev0$converged,constrained_optimizer_converged=best$converged
  )
  outdir <- cfg$TEMPORAL_MODEL_D_BROAD_WINDOW_ROOT
  fwrite(detail,file.path(outdir,paste0("caseweighted_delta_joint_likelihood_",modality,"_disease_details.tsv")),sep="\t")
  saveRDS(list(modality=modality,unrestricted=ev0,constrained=best,cache=cache,details=detail),
          file.path(outdir,paste0("caseweighted_delta_joint_likelihood_",modality,".rds")),compress=FALSE)

  data.table(
    modality=modality,n_diseases=length(ds),n_incident_cases=sum(ww),
    caseweighted_delta_collected=collected_mean,
    caseweighted_delta_refined_unrestricted=G0,
    approximate_SE_independence=approx_se,
    approximate_Wald_z=if(is.finite(approx_se)&&approx_se>0)collected_mean/approx_se else NA_real_,
    approximate_Wald_p=approx_p,
    lambda_constraint=best$lambda,constraint_residual=best$G,
    nll_unrestricted_sum=ev0$nll,nll_constrained_sum=best$nll,
    LRT_caseweighted_delta_zero=LRT,p_caseweighted_delta_zero=p,df=1L,
    n_unrestricted_converged=sum(ev0$converged),n_constrained_converged=sum(best$converged),
    max_abs_delta_refinement=max(abs(ev0$deltas-dcol),na.rm=TRUE),
    test_ok=is.finite(LRT)&is.finite(p)&abs(best$G)<=max(5*constraint_tol,1e-5)
  )
}

RES <- rbindlist(lapply(modalities,run_modality),fill=TRUE)
out <- file.path(cfg$TEMPORAL_MODEL_D_BROAD_WINDOW_ROOT,"caseweighted_delta_joint_likelihood.tsv")
fwrite(RES,out,sep="\t")
cat("\nIncident-case-weighted broad-window delta joint-likelihood test\n")
cat("================================================================\n")
print(RES)
cat("\nOutput: ",out,"\n",sep="")
