#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if(length(args)<1L || length(args)>2L) stop('Usage: Rscript temporal/model_d/10_collect_onestep_r.R config.R [protein|snp|both]')
config_file <- normalizePath(args[1]); modality <- if(length(args)==2L)tolower(args[2]) else 'protein'
e <- new.env(parent=baseenv()); sys.source(config_file,envir=e); cfg <- as.list(e)
mods <- if(modality=='both')c('protein','snp') else modality
if(any(!mods%in%c('protein','snp'))) stop('modality must be protein, snp, or both')
root <- cfg$TEMPORAL_MODEL_D_BROAD_WINDOW_ROOT

for(m in mods) {
  mroot <- file.path(root,m)
  files <- list.files(mroot,pattern='^temporal_r_onestep\\.tsv$',recursive=TRUE,full.names=TRUE)
  if(!length(files)) { warning('No one-step files for ',m); next }
  d <- rbindlist(lapply(files,function(f)tryCatch(fread(f),error=function(e)NULL)),fill=TRUE,use.names=TRUE)
  if(!nrow(d)) { warning('No readable one-step rows for ',m); next }
  if(!'n_incident_0to10'%in%names(d)) d[,n_incident_0to10:=NA_real_]
  d[,valid:=as.logical(r_point_estimate_ok)&is.finite(r_onestep)]
  d[,se_valid:=valid&as.logical(r_se_ok)&is.finite(r_se)&r_se>0]
  ok <- d[valid == TRUE]
  w <- pmax(as.numeric(ok$n_incident_0to10),0)
  have_w <- length(w) && all(is.finite(w)) && sum(w)>0
  mean_u <- if(nrow(ok))mean(ok$r_onestep) else NA_real_
  se_u <- if(nrow(ok) && all(ok$se_valid))sqrt(sum(ok$r_se^2))/nrow(ok) else NA_real_
  mean_w <- if(have_w)sum(w*ok$r_onestep)/sum(w) else NA_real_
  se_w <- if(have_w && all(ok$se_valid))sqrt(sum((w*ok$r_se)^2))/sum(w) else NA_real_
  sm <- data.table(
    modality=m,n_total=nrow(d),n_point_ok=sum(d$valid),n_point_failed=sum(!d$valid),
    n_se_ok=sum(d$se_valid),n_above_1=sum(ok$r_onestep>1),n_below_minus1=sum(ok$r_onestep< -1),
    mean_unweighted=mean_u,se_sampling_unweighted=se_u,
    mean_caseweighted=mean_w,se_sampling_caseweighted=se_w,
    median=if(nrow(ok))median(ok$r_onestep) else NA_real_,
    min=if(nrow(ok))min(ok$r_onestep) else NA_real_,max=if(nrow(ok))max(ok$r_onestep) else NA_real_,
    mean_base_psd=if(nrow(ok))mean(ok$r_base_psd) else NA_real_,
    mean_correction=if(nrow(ok))mean(ok$r_correction) else NA_real_,
    median_abs_correction=if(nrow(ok))median(abs(ok$r_correction)) else NA_real_,
    n_exact_update_globally_valid=if('exact_updated_global_covariance_valid'%in%names(ok))sum(ok$exact_updated_global_covariance_valid%in%TRUE,na.rm=TRUE) else NA_integer_
  )
  fwrite(d,file.path(root,paste0('one_step_r_all_',m,'.tsv')),sep='\t')
  fwrite(sm,file.path(root,paste0('one_step_r_summary_',m,'.tsv')),sep='\t')
  failed <- d[valid == FALSE, .(code,failure_reason)]
  fwrite(failed,file.path(root,paste0('one_step_r_failures_',m,'.tsv')),sep='\t')
  print(sm)
  if(nrow(failed)) { cat('\nFailed codes:\n'); print(failed) }
}
