#!/usr/bin/env Rscript
# ============================================================
# PRIMARY LOCALIZATION / P50
# Bivariate unbounded low-rank REML in (C0, D0_10=C10-C0)
# ============================================================
# Preserves the established localization design:
#   1. five shared outer folds;
#   2. rank proteins in the 80% training sample using absolute incident BLUP;
#   3. fit top-K kernels in the held-out 20%;
#   4. calibrate against the mean held-out full-proteome component;
#   5. weighted increasing isotonic localization curve with L(0)=0,L(P)=1;
#   6. fold bootstrap P25/P50/P75/P90 uncertainty.
#
# The REML likelihood is NOT implemented here. Every fit calls the canonical
# fit_bivariate_unbounded_lowrank_reml() through model/bivariate_unbounded_lowrank_reml_feature_blup.R.

# 1. Read the disease/configuration and load the shared estimator.
suppressPackageStartupMessages(library(data.table))
a<-commandArgs(TRUE)
if(length(a)!=2L)stop("Usage: Rscript paper/03_localization/primary/01_run_P50_bivariate_unbounded_lowrank_reml_C0_C10minusC0.R config.R CODE")
config<-normalizePath(a[1])
code<-a[2]
e<-new.env(parent=baseenv())
sys.source(config,e)
cfg<-as.list(e)
this<-sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])
here<-dirname(normalizePath(this))
root<-Sys.getenv("CANONICAL_PAPER_ROOT")
source(file.path(root,"core", "input","baseline_incident_C0_C10_data.R"))
 source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT"),"shared/folds/expanded_loader.R"))
source(file.path(root,"core", "model","lowrank_multivariate_reml.R"))
source(file.path(root,"core", "model","unbounded_lowrank_reml.R"))
source(file.path(root,"core", "model","bivariate_unbounded_lowrank_reml_feature_blup.R"))
source(file.path(here,"localization_curve.R"))

# 2. Load aligned proteins, cumulative diagnoses, covariates and frozen folds.
# The denominator stays the full-panel denominator even for a top-K subset.
d<-load_baseline_incident_C0_C10_data(cfg,code,load_proteome=TRUE)
X<-d$X
Y<-d$Y_cumulative
C<-d$C
fold<-as.integer(d$fold)
P<-ncol(X)
K_values<-sort(unique(as.integer(trimws(strsplit(cfg$LOCALIZATION_K_VALUES,",",fixed=TRUE)[[1]]))))
K_values<-K_values[is.finite(K_values)&K_values>0&K_values<P]
if(!length(K_values))stop("No valid localization K values")
outdir<-file.path(cfg$LOCALIZATION_BIVARIATE_UNBOUNDED_PRIMARY_ROOT,code)
dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
maxit<-as.integer(cfg$LOCALIZATION_MAXIT)
folds<-sort(unique(fold))

# 3. Define the common held-out fit. A saved spectrum avoids rebuilding
# the same projected full-proteome kernel for each downstream analysis.
fit_one<-function(idx,cols=NULL,denominator,spectrum=NULL){
  XX<-if(is.null(cols))X[idx,,drop=FALSE] else X[idx,cols,drop=FALSE]
  md<-list(code=code,analysis="localization",n_features=ncol(XX))
  if(is.null(spectrum)) fit_bivariate_unbounded_feature_blup(Y[idx,,drop=FALSE],XX,C[idx,,drop=FALSE],denominator=denominator,maxit=maxit,metadata=md)
  else fit_bivariate_unbounded_feature_blup_from_spectrum(Y[idx,,drop=FALSE],XX,C[idx,,drop=FALSE],spectrum=spectrum,maxit=maxit,metadata=md)
}

cache_root<-cfg$LOCALIZATION_SHARED_FULL_PROTEOME_FOLD_SPECTRA_ROOT
if(is.null(cache_root)||!nzchar(cache_root))stop("config missing LOCALIZATION_SHARED_FULL_PROTEOME_FOLD_SPECTRA_ROOT")
need_cache<-c(file.path(cache_root,"full_sample.rds"),unlist(lapply(sort(unique(fold)),function(f)c(file.path(cache_root,paste0("training80_fold",f,".rds")),file.path(cache_root,paste0("heldout20_fold",f,".rds"))))))
if(any(!file.exists(need_cache)))stop("Missing shared localization spectra; run 30_localization_prepare_shared_spectra first")
message(code,": full-sample full-proteome bivariate unbounded reference")
full_sample<-fit_one(seq_len(nrow(Y)),NULL,P,readRDS(file.path(cache_root,"full_sample.rds")))
full_reference<-data.table(code=code,N_full=nrow(Y),P_total=P,
  Vp_full_0to10_obs=full_sample$component_variance_incident_coefficient,
  fit_ok=full_sample$fit$fit_ok,convergence=full_sample$fit$convergence,nll=full_sample$fit$nll,
  model="bivariate_unbounded_lowrank_REML",basis="D0_10=C10-C0,C0")
fwrite(full_reference,file.path(outdir,"full_sample_denominator.tsv"),sep="\t")

rankings<-list()
fullheld<-list()
toprows<-list()
zz<-0L
for(f in folds){
  message(code,": fold ",f," training ranking")
  tr<-which(fold!=f)
te<-which(fold==f)
  trainfit<-fit_one(tr,NULL,P,readRDS(file.path(cache_root,paste0("training80_fold",f,".rds"))))
  rankdt<-data.table(protein=colnames(X),beta_D0_10=trainfit$beta_incident,abs_beta_D0_10=abs(trainfit$beta_incident))
  setorder(rankdt,-abs_beta_D0_10,protein)
rankdt[,rank:=seq_len(.N)]
rankdt[,`:=`(code=code,heldout_fold=f)]
  rankings[[as.character(f)]]<-rankdt
fwrite(rankdt,file.path(outdir,paste0("protein_ranking_fold",f,".tsv")),sep="\t")

  message(code,": fold ",f," held-out full proteome")
  fh<-tryCatch(fit_one(te,NULL,P,readRDS(file.path(cache_root,paste0("heldout20_fold",f,".rds")))),error=function(err)err)
  if(inherits(fh,"error"))stop("Held-out full-proteome fit failed for fold ",f,": ",conditionMessage(fh))
  fullheld[[as.character(f)]]<-data.table(code=code,fold=f,N_test=length(te),Vp_full_heldout_obs=fh$component_variance_incident_coefficient,
                                          convergence=fh$fit$convergence,fit_ok=fh$fit$fit_ok,nll=fh$fit$nll)

  for(K in K_values){
    selected<-rankdt[rank<=K,protein]
cols<-match(selected,colnames(X))
zz<-zz+1L
    z<-tryCatch({ff<-fit_one(te,cols,K)
data.table(code=code,fold=f,K=K,N_test=length(te),Vp_topK_obs=ff$component_variance_incident_coefficient,
                                                  convergence=ff$fit$convergence,fit_ok=ff$fit$fit_ok,nll=ff$fit$nll,error=NA_character_)},
                error=function(err)data.table(code=code,fold=f,K=K,N_test=length(te),Vp_topK_obs=NA_real_,convergence=NA_integer_,fit_ok=FALSE,nll=NA_real_,error=conditionMessage(err)))
    toprows[[zz]]<-z
  }
}
fullheld<-rbindlist(fullheld)
top<-rbindlist(toprows,fill=TRUE)
cal<-mean(fullheld$Vp_full_heldout_obs[is.finite(fullheld$Vp_full_heldout_obs)])
if(!is.finite(cal)||cal<=0)stop("Invalid held-out full-proteome calibration denominator")
top<-merge(top,fullheld[,.(fold,Vp_full_heldout_obs)],by="fold",all.x=TRUE)
top[,`:=`(Vp_full_calibration_obs=cal,localization_ratio_raw_fold=Vp_topK_obs/Vp_full_heldout_obs,localization_ratio_calibrated=Vp_topK_obs/cal)]
fwrite(fullheld,file.path(outdir,"full_proteome_heldout_fits.tsv"),sep="\t")
fwrite(top,file.path(outdir,"localization_fold_results.tsv"),sep="\t")
fwrite(data.table(code=code,mean_heldout_full_proteome_Vp=cal,full_sample_Vp=full_reference$Vp_full_0to10_obs,calibration_factor=cal/full_reference$Vp_full_0to10_obs),file.path(outdir,"localization_calibration.tsv"),sep="\t")
curve<-make_weighted_localization_curve(top,P)
curve[,code:=code]
fwrite(curve,file.path(outdir,"localization_curve.tsv"),sep="\t")
boot<-bootstrap_localization_thresholds(top,P,B=as.integer(cfg$LOCALIZATION_BOOTSTRAP_REPS),seed=as.integer(cfg$LOCALIZATION_FOLD_SEED))
if(!is.null(boot)){boot[,code:=code]
fwrite(boot,file.path(outdir,"localization_fold_bootstrap.tsv"),sep="\t")}
qfun<-function(v,p)if(length(v[is.finite(v)]))as.numeric(quantile(v[is.finite(v)],p,names=FALSE))else NA_real_
summary<-data.table(code=code,P_total=P,P25=P_at_threshold(curve,.25),P50=P_at_threshold(curve,.50),P75=P_at_threshold(curve,.75),P90=P_at_threshold(curve,.90),
                    full_sample_Vp=full_reference$Vp_full_0to10_obs,heldout_calibration_Vp=cal,
                    estimator="bivariate_unbounded_lowrank_REML",basis="D0_10=C10-C0,C0",ranking="absolute training-fold unbounded incident BLUP coefficient",
                    n_folds=length(folds))
if(!is.null(boot))summary[,`:=`(P25_CI_low=qfun(boot$P25,.025),P25_CI_high=qfun(boot$P25,.975),P50_CI_low=qfun(boot$P50,.025),P50_CI_high=qfun(boot$P50,.975),P75_CI_low=qfun(boot$P75,.025),P75_CI_high=qfun(boot$P75,.975),P90_CI_low=qfun(boot$P90,.025),P90_CI_high=qfun(boot$P90,.975))]
fwrite(summary,file.path(outdir,"localization_summary.tsv"),sep="\t")
writeLines(c("primary_localization=bivariate unbounded low-rank REML","cumulative_input=C0,C10","fitted_interval_basis=D0_10=C10-C0,C0","ranking=absolute incident BLUP coefficient in training 80%","evaluation=top-K unbounded REML in held-out 20%","calibration=mean of five held-out full-proteome component estimates","curve=weighted increasing isotonic with anchors L(0)=0,L(P)=1"),file.path(outdir,"provenance.txt"))
message("Primary bivariate-unbounded localization complete: ",code,"; P50=",summary$P50,"; calibration Vp=",signif(cal,5))
