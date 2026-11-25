#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
a<-commandArgs(TRUE);stopifnot(length(a)==3L);config<-normalizePath(a[1]);code<-a[2];outroot<-a[3]
e<-new.env(parent=baseenv());sys.source(config,e);cfg<-as.list(e);root<-cfg$PACKAGE_ROOT;here<-file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'04_prediction/primary')
for(f in c('lowrank_multivariate_reml.R','unbounded_lowrank_reml.R','bivariate_unbounded_lowrank_reml_feature_blup.R'))source(file.path(root,'core/model',f))
source(file.path(root,'paper/04_prediction/prediction_metrics.R'))
source(file.path(here,'hybrid_topK_fixed_remainder_bivariate_unbounded_lowrank_reml_engine.R'))
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'), '06_temporal/secondary/interval_prediction/adapter.R'))
a_all<-readRDS(Sys.getenv("PD_ANALYSIS_BUNDLE"))
inputfile<-file.path('04_prediction/primary/crossfit/model_inputs',code,'baseline_incident_C0_C10.rds')
d<-readRDS(inputfile)
stopifnot(identical(as.character(d$eid),as.character(a_all$eid)),identical(as.integer(d$fold),as.integer(a_all$fold)))
ycal<-a_all$Y[[code]];colnames(ycal)<-c('C0','C5','C10')
stopifnot(identical(as.numeric(ycal[,'C0']),as.numeric(d$Y_cumulative[,'C0'])),identical(as.numeric(ycal[,'C10']),as.numeric(d$Y_cumulative[,'C10'])))
X0<-readRDS(d$canonical_X);X<-X0[d$canonical_row_index,,drop=FALSE];rm(X0);gc()
C<-d$C;fold<-as.integer(d$fold);grid<-as.integer(cfg$PREDICTION_HYBRID_K_GRID)
obj<-list(eid=d$eid,kernel_denominator=d$kernel_denominator)
point_factors<-fread(file.path('02_pdv/primary/disease_fits',paste0(code,'_00.tsv')))
qC<-qr(C)
ytarg<-list(early=as.numeric(ycal[,'C5']-ycal[,'C0']),late=as.numeric(ycal[,'C10']-ycal[,'C5']))
ytargs<-ytarg;ytargets<-ytarg
sc<-data.table(interval=c('0-5 years','5-10 years'),liability_model='all_fixed_effects',scale_valid=TRUE,
 scale=c(point_factors$early_factor*mean(qr.resid(qC,ytarg$early)^2),point_factors$late_factor*mean(qr.resid(qC,ytarg$late)^2)))
all_predictions<-list();all_rows<-list()
complete_file<-file.path(outroot,'summaries',paste0(code,'_paired_predictions.rds'))
if(file.exists(complete_file))quit(save='no')
for(window in c('early','late')){
 TARGET_WINDOW<-window
 Y<-cbind(C0=ycal[,'C0'],C5=ycal[,'C5'],C10=ycal[,'C10'])
 y<-ytargets[[window]];stopifnot(all(Y[,2]>=Y[,1]),all(Y[,3]>=Y[,2]),identical(y,tri_target(Y)))
 cfg$PREDICTION_HYBRID_REMAINDER_FOLD_SPECTRA_ROOT<-file.path(outroot,'remainder_spectra',window)
outdir<-file.path(outroot,'fits',code,window)
resume_file<-file.path(outdir,'crossfit_predictions.tsv.gz')
if(file.exists(resume_file)&&file.exists(file.path(outdir,'fold_covariance_components.rds'))){
 saved<-fread(resume_file,colClasses=list(character='eid'));ix<-match(as.character(obj$eid),saved$eid)
 stopifnot(!anyNA(ix),identical(as.integer(saved$fold[ix]),fold),all(saved$interval_incident[ix]==y))
 pred<-as.matrix(saved[ix,.(score_BLUP,score_hybrid)])
}else{
folds<-sort(unique(fold));if(length(folds)<3L)stop("Need at least three outer folds")
pred<-matrix(NA_real_,nrow(Y),2L,dimnames=list(NULL,c("full_unbounded_REML","hybrid_selected_k")))
choices<-list();validation<-list();diagnostics<-list();coeffs<-list();fit_summaries<-list()
for(f in folds){
 message(code,": outer fold ",f," / nested k selection")
 tr<-which(fold!=f);te<-which(fold==f)
 sel<-select_hybrid_k_nested(Y[tr,,drop=FALSE],X[tr,,drop=FALSE],C[tr,,drop=FALSE],fold[tr],grid,obj$kernel_denominator,
                             cfg$PREDICTION_BIVARIATE_MAXIT,compute_partial_r2,sample_eid=obj$eid[tr],code=code,
                             cache_root=cfg$PREDICTION_HYBRID_REMAINDER_FOLD_SPECTRA_ROOT,
                             shared_full_cache_root=cfg$SHARED_FULL_PROTEOME_FOLD_SPECTRA_ROOT,all_fold_ids=folds)
 ranking<-rank_proteins_training_partial_R2(Y[tr,,drop=FALSE],X[tr,,drop=FALSE],C[tr,,drop=FALSE])
 train_folds<-sort(unique(fold[tr]))
 # For the outer k=0 model, exactly one global fold is excluded, so reuse the
 # phenotype-independent training80 spectrum created for localization/shared use.
 shared0<-shared_full_proteome_spectrum_file_for_training_folds(cfg$SHARED_FULL_PROTEOME_FOLD_SPECTRA_ROOT,folds,train_folds)
 if(is.null(shared0)||!file.exists(shared0))stop("Missing shared outer k=0 spectrum; run 40_prediction_prepare_shared_spectra first")
 base_bundle<-get_or_build_hybrid_remainder_spectrum(X[tr,,drop=FALSE],C[tr,,drop=FALSE],0L,ranking,obj$kernel_denominator,
                    obj$eid[tr],train_folds,cfg$PREDICTION_HYBRID_REMAINDER_FOLD_SPECTRA_ROOT,code,shared0)
 base<-fit_hybrid_topK_fixed_remainder_unbounded(Y[tr,,drop=FALSE],X[tr,,drop=FALSE],C[tr,,drop=FALSE],0L,obj$kernel_denominator,
                    cfg$PREDICTION_BIVARIATE_MAXIT,ranking,spectrum_bundle=base_bundle)
 if(sel$k==0L){hyb<-base}else{
   hyb_bundle<-get_or_build_hybrid_remainder_spectrum(X[tr,,drop=FALSE],C[tr,,drop=FALSE],sel$k,ranking,obj$kernel_denominator,
                    obj$eid[tr],train_folds,cfg$PREDICTION_HYBRID_REMAINDER_FOLD_SPECTRA_ROOT,code,NULL)
   hyb<-fit_hybrid_topK_fixed_remainder_unbounded(Y[tr,,drop=FALSE],X[tr,,drop=FALSE],C[tr,,drop=FALSE],sel$k,obj$kernel_denominator,
                    cfg$PREDICTION_BIVARIATE_MAXIT,ranking,spectrum_bundle=hyb_bundle)
 }
 pred[te,1]<-predict_hybrid_topK_fixed_remainder_unbounded(base,X[te,,drop=FALSE]);pred[te,2]<-predict_hybrid_topK_fixed_remainder_unbounded(hyb,X[te,,drop=FALSE])
 choices[[as.character(f)]]<-data.table(outer_fold=f,selected_k=sel$k,n_train=length(tr),n_test=length(te),selected_proteins=paste(hyb$selected_names,collapse=";"),
                                        full_spectrum_source=base$spectrum_source,hybrid_spectrum_source=hyb$spectrum_source)
 ss<-as.data.table(sel$scores);ss[,outer_fold:=f];validation[[as.character(f)]]<-ss
 dd<-as.data.table(sel$diagnostics);dd[,outer_fold:=f];diagnostics[[as.character(f)]]<-dd
 fit_summaries[[as.character(f)]]<-list(full=list(Sigma_P=base$random_fit$fit$Sigma_P,Sigma_E=base$random_fit$fit$Sigma_E,nll=base$random_fit$fit$nll,fit_ok=base$random_fit$fit$fit_ok,kernel_trace=base$random_fit$kernel_trace),hybrid=list(Sigma_P=hyb$random_fit$fit$Sigma_P,Sigma_E=hyb$random_fit$fit$Sigma_E,nll=hyb$random_fit$fit$nll,fit_ok=hyb$random_fit$fit$fit_ok,kernel_trace=hyb$random_fit$kernel_trace))
 coeffs[[as.character(f)]]<-list(full=base$beta_cumulative,hybrid=hyb$beta_cumulative)
}
if(any(!is.finite(pred)))stop("Incomplete held-out predictions")

 outdir<-file.path(outroot,'fits',code,window);dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
 fwrite(data.table(code=code,eid=obj$eid,fold=fold,baseline_status=if(window=='early')Y[,'C0']else Y[,'C5'],interval_incident=y,score_BLUP=pred[,1],score_hybrid=pred[,2]),file.path(outdir,'crossfit_predictions.tsv.gz'),sep='\t')
 fwrite(rbindlist(choices),file.path(outdir,'selected_k_by_outer_fold.tsv'),sep='\t');fwrite(rbindlist(validation),file.path(outdir,'inner_crossfit_k_selection.tsv'),sep='\t');fwrite(rbindlist(diagnostics,fill=TRUE),file.path(outdir,'inner_fit_diagnostics.tsv'),sep='\t');saveRDS(coeffs,file.path(outdir,'fold_coefficients.rds'));saveRDS(fit_summaries,file.path(outdir,'fold_covariance_components.rds'))
 } # end new fit or resume
 all_predictions[[window]]<-pred
 for(target in c('early','late'))for(j in 1:2){
 target_interval<-if(target=='early')'0-5 years'else '5-10 years'
 scale<-sc[interval==target_interval] # sc contains only the expanded primary factors, one row per interval
 stopifnot(nrow(scale)==1,isTRUE(scale$scale_valid),is.finite(scale$scale))
 rr<-compute_partial_r2(ytargets[[target]],pred[,j],C)
 all_rows[[length(all_rows)+1L]]<-data.table(code=code,training_window=window,evaluation_window=target,method=c('BLUP','hybrid')[j],n=rr$n,n_cases=rr$n_cases,partial_r=rr$r,R2_observed=rr$r2,R2_liability=rr$r2*scale$scale,liability_scale=scale$scale)
 }
}
dir.create(file.path(outroot,'summaries'),recursive=TRUE,showWarnings=FALSE);fwrite(rbindlist(all_rows),file.path(outroot,'summaries',paste0(code,'.tsv')),sep='\t')
saveRDS(list(eid=obj$eid,fold=fold,C=C,targets=ytargets,predictions=all_predictions,scales=sc),file.path(outroot,'summaries',paste0(code,'_paired_predictions.rds')))
writeLines(c('Trivariate joint fitting of C0,C5,C10; interval basis early,late,baseline','Both phenotypes enter training only; held-out outcomes from all intervals excluded from fitting','Separate early-target and late-target protein rankings and nested K choices; vanilla k0 has identical joint model in both paths','Shared canonical folds, participants, covariates and feature geometry; no bivariate fitted coefficients reused','Evaluation: pooled squared partial correlation; expanded covariate-aware multiplier for each interval, including residual observed variance adjustment','Window labels identify the optimization target, not an exclusive set of training outcomes','Common 0-10 incident-case weights for aggregate comparison','Fold covariance components retained; no uncertainty computed here'),file.path(outroot,'summaries',paste0(code,'_provenance.txt')))
