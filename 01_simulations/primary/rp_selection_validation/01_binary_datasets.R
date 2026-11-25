#!/usr/bin/env Rscript
# Binary phenotypes -> fitted age scale -> canonical trivariate REML -> one-step rP.
suppressPackageStartupMessages(library(data.table))
a<-commandArgs(TRUE);stopifnot(length(a)>=2L)
e<-new.env(parent=baseenv());sys.source(a[1],e);cfg<-as.list(e);P<-file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'shared/legacy')
for(f in c('lowrank_multivariate_reml.R','liability_scale.R','unbounded_lowrank_reml.R','trivariate_unbounded_temporal_inference.R','trivariate_unbounded_temporal_onestep.R','trivariate_unbounded_cross_interval_correlation.R'))source(file.path(P,'core/model',f))
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'01_simulations/shared/simulation_helpers.R'))
source(file.path(P,'workflow/legacy/fresh_build/01_simulation_functions.R'));source(file.path(P,'workflow/legacy/fresh_build/liability_scales.R'))
root<-file.path(cfg$SIMULATION_RP_SELECTION_ROOT,'binary');dir.create(root,recursive=TRUE,showWarnings=FALSE)
if(a[2]=='design'){
 configs<-data.table(setting=c('primary','low_PDV','unequal_PDV','rare_incidence'),pdv_early=c(.2,.05,.2,.2),pdv_late=c(.2,.05,.1,.2),p_early_cond=c(.05,.05,.05,.01),p_late_cond=c(.05,.05,.05,.01))
 S<-rbindlist(lapply(1:nrow(configs),function(k)cbind(configs[k],data.table(generating_rP=c(0,.5,.8,.95,.99,1)))))
 S[,`:=`(scenario_id=sprintf('BIN_RP_%02d',.I),n_replicates=ifelse(generating_rP==1,500L,200L),K0=.05,gamma=.04,residual_r=.25)]
 T<-rbindlist(lapply(1:nrow(S),function(k)cbind(S[k],data.table(replicate=seq_len(S$n_replicates[k])))))
 T[,`:=`(task_id=.I,seed=202610120L+.I*17L)]
 fwrite(S,file.path(root,'scenario_manifest.tsv'),sep='\t');fwrite(T,file.path(root,'replicate_manifest.tsv'),sep='\t')
 writeLines(c('Fresh binary validation; does not overwrite Gaussian outputs or pilot.','C0/C5/C10 generated from nested binary interval liabilities; fixed synthetic SourceData geometry G_FULL.','Direct interval-basis canonical trivariate unbounded fit; primary one-step Fisher estimator uses its direct PSD expansion point.','Coverage is assessed against generating rP; realized full-cohort score correlation retained separately.','No clipping for estimates, SEs or confidence intervals; failed/nonidentifiable outputs retained.','Monte Carlo summaries conditional on frozen protein geometry; not validation of every possible disease process.'),file.path(root,'provenance.txt'));quit(save='no')
}
T<-fread(file.path(root,'replicate_manifest.tsv'));t<-T[task_id==as.integer(a[2])];stopifnot(nrow(t)==1L)
od<-file.path(root,'results');dir.create(od,recursive=TRUE,showWarnings=FALSE);out<-file.path(od,sprintf('task_%05d.tsv',t$task_id));if(file.exists(out)){old<-fread(out);stopifnot(nrow(old)==1,old$task_id==t$task_id);quit(save='no')}
start<-proc.time()[3]
g<-readRDS(sim_geometry_file(cfg,'G_FULL'))
# Catch generation/scale/fit/inference failures and preserve them in the denominator.
ans<-tryCatch({
 z<-sim_nested_binary_rp(g,t$pdv_early,t$pdv_late,t$generating_rP,t$residual_r,t$K0,t$p_early_cond,t$p_late_cond,t$gamma,t$seed)
 dt<-data.table(C0=z$C0,C5=z$C5,C10=z$C10,AGE=g$age)
 age<-fit_age_linear_temporal_model(dt$C0,dt$C5,dt$C10,dt$AGE);scales<-make_scales_v5(dt,age)$table
 inp<-sim_make_model_input(g,cbind(C0=z$C0,C5=z$C5,C10=z$C10),c('C0','C5','C10'),scales,t$scenario_id)
 fit<-fit_trivariate_unbounded_lowrank_reml(inp,maxit=4000L)
 inference<-estimate_unbounded_cross_interval_component_correlation_onestep(fit$input_interval,fit$psd_fit,'Fisher')
 row<-as.data.table(summarize_unbounded_cross_interval_component_correlation_onestep(inference))
 row[,`:=`(status='completed',n_prevalent=z$n_prevalent,n_early=z$n_early,n_late=z$n_late,realized_full_cohort_rP=z$realized_rP,base_convergence=fit$psd_fit$convergence,unbounded_convergence=fit$fit$convergence)]
 # Keep the original latent scores and exact binary outcomes for audit.
 saveRDS(list(task=t,age_fit=age,liability_scales=scales,input_interval=fit$input_interval,psd_fit=fit$psd_fit,unbounded_fit=fit$fit,inference=inference,binary_outcomes=dt,generating_scores=z$G),file.path(od,sprintf('task_%05d.rds',t$task_id)),compress=FALSE)
 row
},error=function(err)data.table(status='failed',failure_reason=conditionMessage(err),r_point_estimate_ok=FALSE,r_se_ok=FALSE,r_onestep=NA_real_,r_se=NA_real_))
ans<-cbind(t,ans);ans[,`:=`(N=g$N,P=g$P,elapsed_seconds=proc.time()[3]-start,generating_family='nested_binary_interval_liabilities',input_representation='cumulative_C0_C5_C10')]
tmp<-paste0(out,'.tmp');fwrite(ans,tmp,sep='\t');stopifnot(file.rename(tmp,out));print(ans)
