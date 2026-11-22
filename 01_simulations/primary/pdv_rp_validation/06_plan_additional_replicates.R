#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)<1L || length(args)>2L) stop("Usage: Rscript 06_plan_additional_replicates.R config.R [DESIGN]")
config_file <- normalizePath(args[1]); design <- if(length(args)==2L)tolower(args[2]) else "pilot"
this_file <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1]); here <- dirname(normalizePath(this_file))
source(file.path(here, "..", "..", "shared", "simulation_helpers.R")); cfg <- sim_read_config(config_file)
sdir<-sim_summary_dir(cfg,design); mdir<-sim_manifest_dir(cfg,design)
f<-file.path(sdir,"all_results.tsv"); sf<-file.path(mdir,"scenario_manifest.tsv")
if(!file.exists(f)||!file.exists(sf))stop("Need collected results and scenario manifest")
d<-fread(f);sc<-fread(sf)
max_n<-as.integer(cfg$SIMULATION_PDV_RP_MAX_REPS %||% 2000L)
pdv_mcse<-as.numeric(cfg$SIMULATION_PDV_RP_TARGET_PDV_BIAS_MCSE %||% .005)
diff_mcse<-as.numeric(cfg$SIMULATION_PDV_RP_TARGET_BIV_TRI_MCSE %||% .0025)
rp_mcse<-as.numeric(cfg$SIMULATION_PDV_RP_TARGET_RP_BIAS_MCSE %||% .02)
r1_min<-as.integer(cfg$SIMULATION_PDV_RP_RP1_MIN_REPS %||% 500L)
base_seed<-as.integer(cfg$SIMULATION_PDV_RP_BASE_SEED %||% 20260929L)

plan <- rbindlist(lapply(seq_len(nrow(sc)),function(i){
  s<-sc[i]; z<-d[scenario_id==s$scenario_id & as.logical(fit_ok) & is.finite(estimate)]
  current<-if(nrow(z))uniqueN(z$replicate_id) else 0L; req<-max(current,1L); reasons<-character()
  if(s$family=="pdv_age_linear"){
    for(est in c("bivariate_unbounded_lowrank_REML_C0_C10minusC0","trivariate_unbounded_lowrank_REML_C0_C5minusC0_C10minusC5","univariate_prevalent_excluded")){
      q<-z[estimator==est & estimand=="PDV_0to10"]$bias
      if(length(q)>1){r0<-sim_required_n_from_mcse(sd(q),pdv_mcse,length(q),1L,max_n);req<-max(req,r0);reasons<-c(reasons,paste0(est," bias MCSE"))}
    }
    q<-z[estimator=="bivariate_minus_trivariate_unbounded_lowrank_REML"]$estimate
    if(length(q)>1){r0<-sim_required_n_from_mcse(sd(q),diff_mcse,length(q),1L,max_n);req<-max(req,r0);reasons<-c(reasons,"bivariate-trivariate MCSE")}
    # One central static-liability scenario is the nested-threshold rP=1 calibration target.
    if(isTRUE(s$rp_null_calibration_primary)){req<-max(req,min(r1_min,max_n));reasons<-c(reasons,"rP=1 boundary calibration")}
  } else {
    q<-z[estimator=="unbounded_cross_interval_component_correlation_onestep"]$bias
    if(length(q)>1){r0<-sim_required_n_from_mcse(sd(q),rp_mcse,length(q),1L,max_n);req<-max(req,r0);reasons<-c(reasons,"rP bias MCSE")}
    if(isTRUE(s$rp_null_calibration_primary)){req<-max(req,min(r1_min,max_n));reasons<-c(reasons,"rP=1 boundary calibration")}
  }
  req<-min(max_n,as.integer(req))
  data.table(scenario_id=s$scenario_id,family=s$family,current_valid_replicates=current,recommended_total_replicates=req,
             additional_replicates=max(0L,req-current),reason=paste(unique(reasons),collapse="; "))
}),fill=TRUE)
fwrite(plan,file.path(sdir,"replicate_recommendations.tsv"),sep="\t")

ext <- rbindlist(lapply(seq_len(nrow(plan)),function(i){
  p<-plan[i]; if(p$additional_replicates<=0)return(NULL); s<-sc[scenario_id==p$scenario_id];
  done_ids<-unique(d[scenario_id==p$scenario_id]$replicate_id); start<-if(length(done_ids))max(done_ids)+1L else 1L
  rr<-seq.int(start,length.out=p$additional_replicates)
  data.table(scenario_id=s$scenario_id,scenario_index=s$scenario_index,design=design,family=s$family,geometry_id=s$geometry_id,
             replicate_id=rr,seed=base_seed+s$scenario_index*100000L+rr*1009L)
}),fill=TRUE)
if(nrow(ext)){ext[,task_id:=seq_len(.N)];setcolorder(ext,c("task_id","scenario_id","scenario_index","design","family","geometry_id","replicate_id","seed"))}
extfile<-file.path(mdir,"replicate_manifest_extension.tsv");fwrite(ext,extfile,sep="\t")
cat("Wrote recommendations: ",file.path(sdir,"replicate_recommendations.tsv"),"\n",sep="")
cat("Additional tasks: ",nrow(ext)," -> ",extfile,"\n",sep="")
print(plan)
