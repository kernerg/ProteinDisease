#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if(length(args)<3L || length(args)>4L) stop('Usage: Rscript 02_run_one_replicate.R config.R DESIGN TASK_ID [MANIFEST]')
config_file <- normalizePath(args[1]); design <- tolower(args[2]); task_id <- as.integer(args[3])
this_file <- sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1]); here <- dirname(normalizePath(this_file))
package_root <- normalizePath(file.path(here, "..", "..", "..", "shared", "legacy"))
source(file.path(here, "..", "..", "shared", "simulation_helpers.R"))
cfg <- sim_read_config(config_file)
root <- file.path(cfg$SIMULATION_RP_ONESTEP_ROOT,design)
manifest <- if(length(args)==4L)normalizePath(args[4]) else file.path(root,'manifests','replicate_manifest.tsv')
scfile <- file.path(root,'manifests','scenario_manifest.tsv')
rm <- fread(manifest); sc <- fread(scfile)
if(!is.finite(task_id)||task_id<1||task_id>nrow(rm)) stop('Invalid task_id')
r <- rm[task_id]; s <- sc[scenario_id==r$scenario_id]
if(nrow(s)!=1L) stop('Could not resolve scenario')
geom <- readRDS(sim_geometry_file(cfg,r$geometry_id))

source(file.path(package_root,"core", "model",'lowrank_multivariate_reml.R'))
source(file.path(package_root,"core", "model",'liability_scale.R'))
source(file.path(package_root,"core", "model",'interval_basis_reml.R'))
source(file.path(package_root,"core", "model",'model_d_temporal_inference.R'))
source(file.path(package_root,"core", "model",'model_d_temporal_onestep.R'))

maxit <- as.integer(cfg$SIMULATION_PDV_RP_MAXIT %||% 1800L)
rp_maxit <- as.integer(cfg$SIMULATION_PDV_RP_RP_MAXIT %||% 1500L)
seed <- as.integer(r$seed); set.seed(seed)
outdir <- file.path(root,'results',s$scenario_id); dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
outfile <- file.path(outdir,sprintf('rep_%05d.tsv',as.integer(r$replicate_id)))
if(file.exists(outfile)) { message('Result exists; reusing: ',outfile); quit(save='no',status=0L) }

rows <- list()
add <- function(estimator,true_value,estimate,fit_ok,status='ok',extra=list()) {
  z <- data.table(design=design,scenario_id=s$scenario_id,family=s$family,
                  primary_validation=as.logical(s$primary_validation),replicate_id=as.integer(r$replicate_id),seed=seed,
                  estimator=estimator,true_value=as.numeric(true_value),estimate=as.numeric(estimate),
                  bias=as.numeric(estimate)-as.numeric(true_value),squared_error=(as.numeric(estimate)-as.numeric(true_value))^2,
                  fit_ok=as.logical(fit_ok),status=as.character(status),rp_true=as.numeric(s$rp_true),
                  pdv_early=as.numeric(s$pdv_early),pdv_late=as.numeric(s$pdv_late),residual_r=as.numeric(s$residual_r),
                  N=geom$N,P=geom$P,kernel_rank=geom$rank)
  for(nm in names(extra)) z[,(nm):=extra[[nm]]]
  rows[[length(rows)+1L]] <<- z
}

make_exact <- function() {
  v1 <- as.numeric(s$pdv_early); v2 <- as.numeric(s$pdv_late); rho <- as.numeric(s$rp_true); re <- as.numeric(s$residual_r)
  Sp <- matrix(0,3,3); Sp[1,1]<-v1;Sp[2,2]<-v2;Sp[1,2]<-Sp[2,1]<-rho*sqrt(v1*v2);Sp[3,3]<-.10
  e1 <- 1-v1;e2 <- 1-v2
  Se <- matrix(0,3,3);Se[1,1]<-e1;Se[2,2]<-e2;Se[1,2]<-Se[2,1]<-re*sqrt(e1*e2);Se[3,3]<-.90
  sim_gaussian_spectral_input(geom,Sp,Se,c('D0_5','D5_10','C0'),seed+301L,paste0(s$scenario_id,'_G'))
}
make_stress <- function() {
  z <- sim_nested_binary_rp(geom,as.numeric(s$pdv_early),as.numeric(s$pdv_late),as.numeric(s$rp_true),
                            as.numeric(s$residual_r),.05,.05,.05,.04,seed+401L)
  list(input=sim_make_model_input(geom,cbind(D0_5=z$D1,D5_10=z$D2,C0=z$C0),
                                  c('D0_5','D5_10','C0'),NULL,paste0(s$scenario_id,'_S')),
       realized_rP=z$realized_rP,n_prevalent=z$n_prevalent,n_early=z$n_early,n_late=z$n_late)
}

extra0 <- list()
if(s$family=='rp_gaussian_exact') {
  inp <- make_exact()
} else if(s$family=='rp_nested_binary_stress') {
  zz <- make_stress(); inp <- zz$input
  extra0 <- list(realized_rP=zz$realized_rP,n_prevalent=zz$n_prevalent,n_incident_0to5=zz$n_early,n_incident_5to10=zz$n_late)
} else stop('Unknown family')

ref <- tryCatch(fit_multivariate_lowrank_reml(inp,maxit=maxit),error=function(e)e)
if(inherits(ref,'error')) {
  add('one_step_unbounded_r_v9',s$rp_true,NA_real_,FALSE,conditionMessage(ref),extra0)
  add('bounded_r_reml',s$rp_true,NA_real_,FALSE,conditionMessage(ref),extra0)
} else {
  base_r <- if(ref$Sigma_P[1,1]>0&&ref$Sigma_P[2,2]>0)ref$Sigma_P[1,2]/sqrt(ref$Sigma_P[1,1]*ref$Sigma_P[2,2]) else NA_real_
  add('psd_base_normalized_covariance',s$rp_true,base_r,is.finite(base_r),'diagnostic_only',extra0)

  one <- tryCatch(model_d_temporal_onestep_r(inp,ref,preferred_method='Fisher'),error=function(e)e)
  if(inherits(one,'error')) {
    add('one_step_unbounded_r_v9',s$rp_true,NA_real_,FALSE,conditionMessage(one),extra0)
  } else {
    ex <- c(extra0,list(r_se=one$r_se,r_base_psd=one$r_base,r_correction=one$r_correction,
                       p_r_equal_1=one$p_r_equal_1,coverage_95=isTRUE(one$se_ok)&&s$rp_true>=one$r_CI_low&&s$rp_true<=one$r_CI_high,
                       estimate_gt_1=isTRUE(one$point_ok)&&one$r_onestep>1,
                       estimate_lt_1=isTRUE(one$point_ok)&&one$r_onestep<1,
                       information_method=one$method,information_condition=one$information_condition,
                       score_norm=one$score_norm,max_parameter_step_z=one$max_parameter_step_z,
                       exact_updated_global_covariance_valid=one$exact_updated_global_covariance_valid,
                       exact_updated_r=one$exact_updated_r))
    add('one_step_unbounded_r_v9',s$rp_true,one$r_onestep,isTRUE(one$point_ok),'ok',ex)
  }

  bd <- tryCatch(model_d_fit_interval_correlation(inp,ref,maxit=rp_maxit,profile=FALSE),error=function(e)e)
  if(inherits(bd,'error')) {
    add('bounded_r_reml',s$rp_true,NA_real_,FALSE,conditionMessage(bd),extra0)
  } else {
    b <- bd$summary[1,]
    ex <- c(extra0,list(r_se=as.numeric(b$r_se),p_r_equal_1=as.numeric(b$p_r_equal_1),
                       estimate_gt_1=as.numeric(b$r_temporal)>1,estimate_lt_1=as.numeric(b$r_temporal)<1))
    add('bounded_r_reml',s$rp_true,as.numeric(b$r_temporal),is.finite(b$r_temporal),'ok',ex)
  }
}

out <- rbindlist(rows,fill=TRUE,use.names=TRUE)
fwrite(out,outfile,sep='\t')
message('One-step rP simulation complete: ',s$scenario_id,' rep ',r$replicate_id)
