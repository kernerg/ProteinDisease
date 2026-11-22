#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
args<-commandArgs(trailingOnly=TRUE)
if(length(args)<1L||length(args)>2L)stop('Usage: Rscript 06_plan_additional_replicates.R config.R [DESIGN]')
config_file<-normalizePath(args[1]);design<-if(length(args)==2L)tolower(args[2]) else 'pilot'
e<-new.env(parent=baseenv());sys.source(config_file,envir=e);cfg<-as.list(e)
root<-file.path(cfg$SIMULATION_RP_ONESTEP_ROOT,design);mdir<-file.path(root,'manifests')
sc<-fread(file.path(mdir,'scenario_manifest.tsv'));d<-fread(file.path(root,'summary','all_results.tsv'))
target<-as.numeric(if(!is.null(cfg$SIMULATION_PDV_RP_TARGET_RP_BIAS_MCSE))cfg$SIMULATION_PDV_RP_TARGET_RP_BIAS_MCSE else .02)
maxn<-as.integer(if(!is.null(cfg$SIMULATION_PDV_RP_MAX_REPS))cfg$SIMULATION_PDV_RP_MAX_REPS else 2000L)
r1min<-as.integer(if(!is.null(cfg$SIMULATION_PDV_RP_RP1_MIN_REPS))cfg$SIMULATION_PDV_RP_RP1_MIN_REPS else 500L)
need<-sc[,{
  z<-d[scenario_id==.BY$scenario_id & estimator=='one_step_unbounded_r_v9' & valid==TRUE]
  n<-nrow(z); req<-n
  if(n>1 && is.finite(sd(z$bias)) && target>0)req<-ceiling((sd(z$bias)/target)^2)
  if(family[1]=='rp_gaussian_exact'&&abs(rp_true[1]-1)<1e-12)req<-max(req,r1min)
  req<-min(maxn,max(req,n_reps_initial[1]));.(n_current=n,n_required=req,n_add=max(0,req-n))
},by=.(scenario_id,scenario_index,design,family,geometry_id,rp_true,n_reps_initial)]
rows<-list();tid<-1L
for(i in seq_len(nrow(need))) if(need$n_add[i]>0){ start<-need$n_current[i]+1L;rr<-seq.int(start,length.out=need$n_add[i]);
  rows[[length(rows)+1L]]<-data.table(task_id=seq.int(tid,length.out=length(rr)),scenario_id=need$scenario_id[i],scenario_index=need$scenario_index[i],
    design=design,family=need$family[i],geometry_id=need$geometry_id[i],replicate_id=rr,
    seed=as.integer((cfg$SIMULATION_PDV_RP_BASE_SEED+900000L)+need$scenario_index[i]*100000L+rr*1009L));tid<-tid+length(rr)}
ext<-if(length(rows))rbindlist(rows) else data.table()
fwrite(need,file.path(root,'summary','replicate_recommendations.tsv'),sep='\t')
fwrite(ext,file.path(mdir,'replicate_manifest_extension.tsv'),sep='\t')
print(need);cat('Additional tasks: ',nrow(ext),'\n',sep='')
