#!/usr/bin/env Rscript
# Production BLUP ranking / held-out unbounded-REML localization validation.
# Oracle is greedy variance capture of the noiseless score on this frozen cohort,
# not a proof of the globally minimal subset among correlated proteins.
suppressPackageStartupMessages(library(data.table))
a<-commandArgs(TRUE);stopifnot(length(a)>=1)
P<-Sys.getenv('PROTEINDISEASE_PAPER_PACKAGE_ROOT');source(file.path(P,'config.R'))
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'), '01_simulations/shared/simulation_helpers.R'))
source(file.path(P,'core/model/lowrank_multivariate_reml.R'));source(file.path(P,'core/model/unbounded_lowrank_reml.R'));source(file.path(P,'core/model/bivariate_unbounded_lowrank_reml_feature_blup.R'))
source(file.path(P,'workflow/legacy/fresh_build/01_simulation_functions.R'));source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'), '03_localization/primary/localization_curve.R'))
root<-file.path(Sys.getenv('PD_RUN_ROOT'),'01_simulations/secondary/localization_validation');cache<-file.path(Sys.getenv('PD_RUN_ROOT'),'shared/intermediates/localization_validation/G_FULL_5fold_seed20261010')
dir.create(root,recursive=TRUE,showWarnings=FALSE)
if(a[1]=='design'){
 sc<-CJ(pdv_true=c(.05,.2),n_causal=c(20L,200L,1000L));sc[,`:=`(scenario_id=sprintf('LOC_%02d',seq_len(.N)),K0=.05,gamma=.04,N=30000L,P=1000L)]
 tasks<-sc[rep(seq_len(.N),each=100L)];tasks[,replicate_id:=rep(1:100,nrow(sc))];tasks[,`:=`(task_id=seq_len(.N),seed=20261010L+seq_len(.N)*13L)]
 fwrite(sc,file.path(root,'scenario_manifest.tsv'),sep='\t');fwrite(tasks,file.path(root,'replicate_manifest.tsv'),sep='\t');quit(save='no')
}
g<-readRDS(file.path(Sys.getenv('PD_RUN_ROOT'),'01_simulations/shared/geometries/G_FULL.rds'));set.seed(20261010L);fold<-sample(rep(1:5,length.out=g$N))
if(a[1]=='geometry'){
 if(file.exists(file.path(cache,'COMPLETE')))quit(save='no')
 dir.create(cache,recursive=TRUE,showWarnings=FALSE)
 for(f in 1:5)for(role in c('train','heldout')){
  ix<-which(if(role=='train')fold!=f else fold==f)
  sp<-bivariate_unbounded_feature_spectrum(g$X[ix,,drop=FALSE],qr(g$C[ix,,drop=FALSE]),g$P)
  saveRDS(sp,file.path(cache,paste0(role,'_',f,'.rds')),compress=FALSE)
 }
 Xr<-qr.resid(g$qrC,g$X);saveRDS(crossprod(Xr)/g$n_eff,file.path(cache,'oracle_covariance.rds'),compress=FALSE)
 writeLines('complete',file.path(cache,'COMPLETE'));quit(save='no')
}
if(a[1]=='collect'){
 fs<-list.files(file.path(root,'results'),pattern='[.]tsv$',full.names=TRUE);stopifnot(length(fs)>0)
 z<-rbindlist(lapply(fs,fread),fill=TRUE);fwrite(z,file.path(root,'all_results.tsv'),sep='\t')
 summary<-z[status=='ok',.(n=.N,mean_oracle_P50=mean(oracle_greedy_P50),mean_estimated_P50=mean(estimated_P50),fraction_at_or_above_oracle=mean(estimated_P50>=oracle_greedy_P50),mean_difference=mean(estimated_P50-oracle_greedy_P50),fraction_interpolated_at_or_above_oracle=mean(estimated_P50_interpolated>=oracle_greedy_P50),mean_interpolated_P50=mean(estimated_P50_interpolated)),by=.(pdv_true,n_causal)]
 fwrite(summary,file.path(root,'validation_summary.tsv'),sep='\t');quit(save='no')
}
stopifnot(a[1]=='fit',file.exists(file.path(cache,'COMPLETE')))
task<-fread(file.path(root,'replicate_manifest.tsv'))[as.integer(a[2])];stopifnot(nrow(task)==1)
set.seed(task$seed);b<-numeric(g$P);idx<-sample.int(g$P,task$n_causal);b[idx]<-rnorm(length(idx));G<-as.numeric(qr.resid(g$qrC,g$X%*%b));G<-G*sqrt(task$pdv_true/var(G));E<-as.numeric(sim_residual_random_effect(g,matrix(1-task$pdv_true),task$seed+7L));tr<-sim_age_linear_traits(G+E,g$age,task$gamma,task$K0);Y<-cbind(C0=tr$C0,C10=tr$C10)
K<-as.integer(strsplit(LOCALIZATION_K_VALUES,',',fixed=TRUE)[[1]]);K<-sort(unique(K[K<g$P]));top<-list();held<-list();j<-0L
for(f in 1:5){
 ix<-which(fold!=f);te<-which(fold==f)
 z<-fit_bivariate_unbounded_feature_blup_from_spectrum(Y[ix,,drop=FALSE],g$X[ix,,drop=FALSE],g$C[ix,,drop=FALSE],readRDS(file.path(cache,paste0('train_',f,'.rds'))),maxit=LOCALIZATION_MAXIT)
 rank<-order(-abs(z$beta_incident),seq_len(g$P))
 h<-fit_bivariate_unbounded_feature_blup_from_spectrum(Y[te,,drop=FALSE],g$X[te,,drop=FALSE],g$C[te,,drop=FALSE],readRDS(file.path(cache,paste0('heldout_',f,'.rds'))),maxit=LOCALIZATION_MAXIT)
 held[[f]]<-data.table(fold=f,Vp_full_heldout_obs=h$component_variance_incident_coefficient)
 for(k in K){j<-j+1L;ff<-tryCatch(fit_bivariate_unbounded_feature_blup(Y[te,,drop=FALSE],g$X[te,rank[1:k],drop=FALSE],g$C[te,,drop=FALSE],denominator=k,maxit=LOCALIZATION_MAXIT),error=function(e)e)
 top[[j]]<-data.table(fold=f,K=k,fit_ok=!inherits(ff,'error'),fit_error=if(inherits(ff,'error'))conditionMessage(ff)else NA_character_,Vp_topK_obs=if(inherits(ff,'error'))NA_real_ else ff$component_variance_incident_coefficient)}
}
top<-rbindlist(top);held<-rbindlist(held);stopifnot(nrow(top)==5L*length(K),all(top$fit_ok),all(is.finite(top$Vp_topK_obs)),all(is.finite(held$Vp_full_heldout_obs)));cal<-mean(held$Vp_full_heldout_obs);if(!is.finite(cal)||cal<=0)stop('Invalid held-out calibration')
top[,localization_ratio_calibrated:=Vp_topK_obs/cal];curve<-make_weighted_localization_curve(top,g$P);estimated<-P_at_threshold(curve,.5);hit<-which(curve$isotonic_ratio>=.5)[1];lo<-hit-1L;estimated_interp<-if(hit<=1L)curve$K[hit]else curve$K[lo]+(.5-curve$isotonic_ratio[lo])/(curve$isotonic_ratio[hit]-curve$isotonic_ratio[lo])*(curve$K[hit]-curve$K[lo])
# Empirical oracle uses the noiseless generating score and fixed geometry.
V<-readRDS(file.path(cache,'oracle_covariance.rds'));c<-as.numeric(crossprod(qr.resid(g$qrC,g$X),G)/g$n_eff);total<-sum(G^2)/g$n_eff;explained<-0;oracle<-NA_integer_;selected<-integer()
for(k in seq_len(g$P)){
 gain<-c^2/pmax(diag(V),1e-12);gain[selected]<- -Inf;s<-which.max(gain);explained<-explained+gain[s];selected<-c(selected,s)
 if(explained/total>=.5){oracle<-k;break}
 v<-V[,s];vs<-V[s,s];cs<-c[s];V<-V-tcrossprod(v)/vs;c<-c-v*cs/vs
}
od<-file.path(root,'results');dir.create(od,recursive=TRUE,showWarnings=FALSE)
z<-cbind(task,data.table(estimated_P50=estimated,estimated_P50_interpolated=estimated_interp,oracle_greedy_P50=oracle,status='ok',all_subset_fits_ok=all(top$fit_ok),threshold_definition='first_tested_K; interpolation_saved_separately',oracle_definition='greedy_noiseless_score_capture_on_frozen_cohort'))
fwrite(z,file.path(od,sprintf('task_%05d.tsv',task$task_id)),sep='\t');saveRDS(list(task=task,curve=curve,fold_results=top,heldout=held),file.path(od,sprintf('task_%05d.rds',task$task_id)),compress=FALSE)
