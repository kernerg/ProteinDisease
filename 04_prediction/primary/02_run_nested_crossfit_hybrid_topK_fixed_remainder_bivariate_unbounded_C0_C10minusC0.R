#!/usr/bin/env Rscript
# PRIMARY PREDICTION: nested-cross-fit top-k fixed proteins + remainder random kernel.
# Random remainder is fit by the canonical bivariate unbounded low-rank REML on
# (C0, D0_10=C10-C0). Held-out outcomes are never used to rank proteins or choose k.
# Expensive remainder-proteome spectra are persistent SourceData intermediates.
# 1. Load configuration and the exact shared bivariate/hybrid implementation.
suppressPackageStartupMessages(library(data.table))
a<-commandArgs(TRUE)
if(length(a)!=2L)stop("Usage: Rscript paper/04_prediction/primary/02_run_nested_crossfit_hybrid_topK_fixed_remainder_bivariate_unbounded_C0_C10minusC0.R config.R CODE")
config<-normalizePath(a[1])
code<-a[2]
e<-new.env(parent=baseenv())
sys.source(config,e)
cfg<-as.list(e)
this<-sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])
here<-dirname(normalizePath(this))
root<-Sys.getenv("CANONICAL_PAPER_ROOT")
source(file.path(root,"core", "model","lowrank_multivariate_reml.R"))
source(file.path(root,"core", "model","unbounded_lowrank_reml.R"))
source(file.path(root,"core", "model","bivariate_unbounded_lowrank_reml_feature_blup.R"))
source(file.path(root,"paper","04_prediction","prediction_metrics.R"))
source(file.path(here,"hybrid_topK_fixed_remainder_bivariate_unbounded_lowrank_reml_engine.R"))
if(is.null(cfg$PREDICTION_HYBRID_REMAINDER_FOLD_SPECTRA_ROOT))stop("config missing PREDICTION_HYBRID_REMAINDER_FOLD_SPECTRA_ROOT")
# 2. Align the cached disease inputs to the canonical protein matrix.
# Input rows, fold IDs and kernel normalization must match the training caches.
infile<-file.path(cfg$PREDICTION_HYBRID_PRIMARY_ROOT,"model_inputs",code,"baseline_incident_C0_C10.rds")
if(!file.exists(infile))stop("Missing prediction input: ",infile)
obj<-readRDS(infile)
X0<-readRDS(obj$canonical_X)
X<-X0[obj$canonical_row_index,,drop=FALSE]
rm(X0)
if(ncol(X)!=obj$P||any(!is.finite(X)))stop("Canonical proteome mismatch")
Y<-obj$Y_cumulative
C<-obj$C
fold<-as.integer(obj$fold)
y<-obj$D0_10
grid<-as.integer(cfg$PREDICTION_HYBRID_K_GRID)
folds<-sort(unique(fold))
if(length(folds)<3L)stop("Need at least three outer folds")
pred<-matrix(NA_real_,nrow(Y),2L,dimnames=list(NULL,c("full_unbounded_REML","hybrid_selected_k")))
choices<-list()
validation<-list()
diagnostics<-list()
coeffs<-list()
# 3. For each untouched outer fold, choose the number of fixed proteins
# using only its four training folds. Then refit on all outer-training rows.
for(f in folds){
 message(code,": outer fold ",f," / nested k selection")
 tr<-which(fold!=f)
te<-which(fold==f)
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
 # Predict both models on the held-out participants; their outcomes played
# no role in the rankings, selection of k, or fitted protein coefficients.
pred[te,1]<-predict_hybrid_topK_fixed_remainder_unbounded(base,X[te,,drop=FALSE])
pred[te,2]<-predict_hybrid_topK_fixed_remainder_unbounded(hyb,X[te,,drop=FALSE])
 choices[[as.character(f)]]<-data.table(outer_fold=f,selected_k=sel$k,n_train=length(tr),n_test=length(te),selected_proteins=paste(hyb$selected_names,collapse=";"),
                                        full_spectrum_source=base$spectrum_source,hybrid_spectrum_source=hyb$spectrum_source)
 ss<-as.data.table(sel$scores)
ss[,outer_fold:=f]
validation[[as.character(f)]]<-ss
 dd<-as.data.table(sel$diagnostics)
dd[,outer_fold:=f]
diagnostics[[as.character(f)]]<-dd
 coeffs[[as.character(f)]]<-list(full=base$beta_cumulative,hybrid=hyb$beta_cumulative)
}
if(any(!is.finite(pred)))stop("Incomplete held-out predictions")
pdvfile<-obj$pdv_unbounded_summary
if(!file.exists(pdvfile))stop("Missing canonical unbounded PDV summary: ",pdvfile)
pdv<-fread(pdvfile)
if(nrow(pdv)!=1L)stop("Expected one PDV summary row")
pdv_liab<-as.numeric(pdv$PDV_liability[1])
pdv_obs<-as.numeric(pdv$PDV_observed[1])
scale<-as.numeric(obj$liability_scale)
if(!is.finite(pdv_liab)||!is.finite(pdv_obs)||pdv_obs<=0)stop("Invalid canonical PDV denominator")
outdir<-file.path(cfg$PREDICTION_HYBRID_PRIMARY_ROOT,"fits",code)
dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
fwrite(data.table(code=code,eid=obj$eid,fold=fold,C0=Y[,"C0"],C10=Y[,"C10"],D0_10=y,score_full_unbounded=pred[,1],score_hybrid=pred[,2]),file.path(outdir,"crossfit_predictions.tsv.gz"),sep="\t")
fwrite(rbindlist(choices),file.path(outdir,"selected_k_by_outer_fold.tsv"),sep="\t")
fwrite(rbindlist(validation),file.path(outdir,"inner_crossfit_k_selection.tsv"),sep="\t")
fwrite(rbindlist(diagnostics,fill=TRUE),file.path(outdir,"inner_fit_diagnostics.tsv"),sep="\t")
rows<-rbindlist(lapply(seq_len(ncol(pred)),function(j){rr<-compute_partial_r2(y,pred[,j],C)
data.table(code=code,method=colnames(pred)[j],n=rr$n,n_cases=rr$n_cases,partial_r=rr$r,R2_observed=rr$r2,R2_liability=rr$r2*scale,PDV_observed=pdv_obs,PDV_liability=pdv_liab,recovery_fraction=rr$r2/pdv_obs)}))
rows[,analysis_role:=c("secondary_full_unbounded_REML","primary_hybrid_crossfit")]
fwrite(rows,file.path(outdir,"summary.tsv"),sep="\t")
saveRDS(coeffs,file.path(outdir,"fold_coefficients.rds"),compress=FALSE)
writeLines(c("primary_method=hybrid top-k proteins fixed + remaining proteome random",paste0("k_grid=",paste(grid,collapse=",")),"k_selection=nested cross-fit using training outcomes only","outer_folds=canonical shared five-fold map","inner_folds=remaining labels from the same canonical shared five-fold map","random_component=bivariate unbounded low-rank REML in interval basis (D0_10=C10-C0,C0)",paste0("hybrid_spectrum_cache=",cfg$PREDICTION_HYBRID_REMAINDER_FOLD_SPECTRA_ROOT),paste0("shared_full_proteome_spectrum_cache=",cfg$SHARED_FULL_PROTEOME_FOLD_SPECTRA_ROOT),paste0("PDV_denominator=",pdvfile)),file.path(outdir,"provenance.txt"))
message("Primary hybrid prediction complete: ",code,"; selected k by fold=",paste(rbindlist(choices)$selected_k,collapse=","),"; hybrid R2 liability=",signif(rows[method=="hybrid_selected_k"]$R2_liability,5))
