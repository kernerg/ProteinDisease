#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if(length(args)<1L||length(args)>2L) stop('Usage: Rscript 04_collect_results.R config.R [DESIGN]')
config_file <- normalizePath(args[1]); design <- if(length(args)==2L)tolower(args[2]) else 'pilot'
e <- new.env(parent=baseenv());sys.source(config_file,envir=e);cfg<-as.list(e)
root <- file.path(cfg$SIMULATION_RP_ONESTEP_ROOT,design)
files <- list.files(file.path(root,'results'),pattern='^rep_[0-9]+\\.tsv$',recursive=TRUE,full.names=TRUE)
if(!length(files)) stop('No results under ',root)
d <- rbindlist(lapply(files,function(f)tryCatch(fread(f),error=function(e)NULL)),fill=TRUE,use.names=TRUE)
d[,valid:=as.logical(fit_ok)&is.finite(estimate)]
sm <- d[,{
  x <- estimate[valid]; b <- bias[valid]
  secol <- if('r_se'%in%names(.SD))r_se[valid] else rep(NA_real_,length(x))
  covcol <- if('coverage_95'%in%names(.SD))coverage_95[valid] else rep(NA,length(x))
  list(n=.N,n_valid=length(x),valid_fraction=mean(valid),true_value=unique(true_value)[1],
       mean_estimate=if(length(x))mean(x) else NA_real_,sd_estimate=if(length(x)>1)sd(x) else NA_real_,
       mean_bias=if(length(b))mean(b) else NA_real_,mcse_bias=if(length(b)>1)sd(b)/sqrt(length(b)) else NA_real_,
       rmse=if(length(b))sqrt(mean(b^2)) else NA_real_,median=if(length(x))median(x) else NA_real_,
       q025=if(length(x))quantile(x,.025,names=FALSE) else NA_real_,q975=if(length(x))quantile(x,.975,names=FALSE) else NA_real_,
       fraction_gt_1=if(length(x))mean(x>1) else NA_real_,fraction_lt_1=if(length(x))mean(x<1) else NA_real_,
       fraction_abs_gt_2=if(length(x))mean(abs(x)>2) else NA_real_,fraction_abs_gt_5=if(length(x))mean(abs(x)>5) else NA_real_,
       mean_reported_se=if(any(is.finite(secol)))mean(secol,na.rm=TRUE) else NA_real_,
       coverage_95=if(any(!is.na(covcol)))mean(as.logical(covcol),na.rm=TRUE) else NA_real_)
},by=.(design,scenario_id,family,primary_validation,estimator,rp_true,pdv_early,pdv_late,residual_r)]
dir.create(file.path(root,'summary'),recursive=TRUE,showWarnings=FALSE)
fwrite(d,file.path(root,'summary','all_results.tsv'),sep='\t')
fwrite(sm,file.path(root,'summary','estimator_summary.tsv'),sep='\t')
print(sm[family=='rp_gaussian_exact'&estimator%in%c('one_step_unbounded_r_v9','bounded_r_reml')])
