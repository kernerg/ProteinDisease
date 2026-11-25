#!/usr/bin/env Rscript
# Assemble original binary raw estimates and the600 corrected estimates.
suppressPackageStartupMessages(library(data.table))
a<-commandArgs(TRUE);stopifnot(length(a)==1L)
e<-new.env(parent=baseenv());sys.source(a[1],e);cfg<-as.list(e)
root<-cfg$SIMULATION_RP_SELECTION_ROOT;dest<-file.path(root,'summary')
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
tasks<-fread(file.path(root,'binary/replicate_manifest.tsv'))[setting=='primary']
files<-file.path(root,'binary/results',sprintf('task_%05d.tsv',tasks$task_id))
if(!all(file.exists(files)))stop('Original binary raw-correlation fits missing.')
x<-rbindlist(lapply(files,fread));stopifnot(nrow(x)==1500L,!anyDuplicated(x$task_id))
if(any(!x$r_point_estimate_ok|!is.finite(x$r_onestep)))stop('Invalid raw correlation fits; do not silently change the original replicate counts.')
b<-x[,.(panel='c',r_true=generating_rP[1],n=.N,mean=mean(r_onestep),mcse=sd(r_onestep)/sqrt(.N)),by=generating_rP]
stopifnot(all(b$n==ifelse(b$r_true==1,500L,200L)))
b[,generating_rP:=NULL];fwrite(b,file.path(dest,'uncorrected_binary_summary.tsv'),sep='\t')
f<-file.path(root,'analytical/results',paste0(1:600,'.tsv'))
if(!all(file.exists(f)))stop('Corrected analytical results missing.')
y<-rbindlist(lapply(f,fread));stopifnot(nrow(y)==600L,all(y$status=='passed'))
fwrite(y,file.path(dest,'analytical_results.tsv'),sep='\t')
y[,`:=`(kind='simulation',method='three_component',assumed_residual_rho=0,
         corrected_one_step=estimate,true_value=true_r,scenario_id=paste0('rp_',true_r))]
fwrite(y,file.path(dest,'original_normalized_corrected_points.tsv'),sep='\t')
# The public validator checks all task joins, normalization labels and counts.
cmd<-file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'01_simulations/primary/rp_selection_validation/03_collect_results.R')
status<-system2(file.path(R.home('bin'),'Rscript'),shQuote(c(cmd,file.path(dest,'analytical_results.tsv'),file.path(root,'correction_tasks.tsv'),dest)))
if(status!=0L)stop('Corrected-result validation failed.')
