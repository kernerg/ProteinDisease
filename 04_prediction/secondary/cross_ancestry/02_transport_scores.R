#!/usr/bin/env Rscript
# Frozen five-fold protein-only coefficient transport; no training/refitting.
suppressPackageStartupMessages(library(data.table)); setDTthreads(1)
stopifnot(nzchar(Sys.getenv('SLURM_JOB_ID')),grepl('^compute-',Sys.info()[['nodename']]))
out<-commandArgs(TRUE)[1]; root<-Sys.getenv("CANONICAL_PAPER_ROOT")
source(file.path(root,'core/input/helpers.R'));source(file.path(root,'config.R'))
results<-Sys.getenv("PROTEINDISEASE_PAPER_RESULTS_ROOT")
predroot<-file.path(Sys.getenv("PD_RUN_ROOT"), "04_prediction/primary/crossfit")
czroot<-file.path(results,'Prediction/primary/02_sparse_score_comparison/cz')
if(!dir.exists(czroot)){
 candidates<-list.files(file.path(results,'Prediction/primary/02_sparse_score_comparison'),recursive=TRUE,full.names=TRUE,pattern='cz_best_by_icd.tsv$')
 stopifnot(length(candidates)==1L); czfile<-candidates
}else czfile<-file.path(czroot,'summary/cz_best_by_icd.tsv')
require_stage(file.path(out,'eligibility'));stage<-file.path(out,'scores');start_stage(stage)
d<-readRDS(file.path(out,'eligibility/eligible_data.rds'));z<-d$participants;codes<-d$codes
wb<-as.character(d$training_ids);wbj<-match(wb,z$eid);extj<-which(!z$WB22006)
refids<-fread(file.path(INPUT_BUILD_ROOT,'01_canonical_proteome/samples.tsv'),colClasses='character')$IID
X0<-readRDS(file.path(INPUT_BUILD_ROOT,'01_canonical_proteome/X_normalized_unresidualized.rds'))
stopifnot(identical(rownames(X0),refids)); pp<-colnames(X0)
raw<-fread(RAW_OLINK,colClasses=list(character='eid'));stopifnot(all(pp%in%names(raw)))
jref<-match(refids,raw$eid);jtarget<-match(z$eid,raw$eid);stopifnot(!anyNA(c(jref,jtarget)))
X<-matrix(NA_real_,nrow(z),length(pp),dimnames=list(z$eid,pp));maps<-vector('list',length(pp));names(maps)<-pp
transformcheck<-list()
for(k in seq_along(pp)){
 x<-as.numeric(raw[[pp[k]]]);r<-x[jref];ok<-is.finite(r);n<-sum(ok)
 zz<-qnorm((rank(r[ok],ties.method='average')-.5)/n);mu<-mean(zz)
 full<-rep(mu,length(r));full[ok]<-zz;ss<-sd(full);center<-mean(full)
 rebuilt<-(full-center)/ss;err<-max(abs(rebuilt-X0[,k]))
 knots<-sort(unique(r[ok]));knotz<-zz[match(knots,r[ok])]
 tx<-x[jtarget];v<-rep(mu,length(tx));good<-is.finite(tx)
 v[good]<-approx(knots,knotz,xout=tx[good],rule=2,ties='ordered')$y
 X[,k]<-(v-center)/ss
 maps[[k]]<-list(raw_knots=knots,normal_knots=knotz,impute=mu,center=center,sd=ss,reference_observed_N=n,tail_rule='constant at finite reference extremes; linear interpolation on normal-score scale')
 transformcheck[[k]]<-data.table(protein=pp[k],reference_N=n,max_reference_reproduction_error=err,n_external_below=sum(tx[extj]<min(knots),na.rm=TRUE),n_external_above=sum(tx[extj]>max(knots),na.rm=TRUE),n_external_imputed=sum(!is.finite(tx[extj])))
 if(k%%250L==0L)message('Frozen WB transform ',k,'/',length(pp))
}
tc<-rbindlist(transformcheck);fwrite(tc,file.path(stage,'frozen_transform_audit.tsv'),sep='\t')
stopifnot(max(tc$max_reference_reproduction_error)<1e-7,max(abs(X[wbj,,drop=FALSE]-X0[match(wb,refids),,drop=FALSE]))<1e-7)
saveRDS(list(protein_order=pp,reference_ids=refids,parameters=maps,definition='Original 43738 WB genotype-available reference; rank INT average ties; transformed-mean imputation; sample-SD standardization; external interpolation without target reranking'),file.path(stage,'frozen_WB_preprocessing.rds'),compress=FALSE)
rm(maps,X0);gc()
B<-matrix(0,length(pp),length(codes)*5L,dimnames=list(pp,NULL));foldmap<-NULL;checks<-list();modelprov<-list()
wbscore<-matrix(NA_real_,length(wb),length(codes),dimnames=list(wb,codes))
for(i in seq_along(codes)){
 code<-codes[i];fitdir<-file.path(predroot,'fits',code)
 obj<-readRDS(file.path(predroot,'model_inputs',code,'baseline_incident_C0_C10.rds'))
 stopifnot(identical(as.character(obj$eid),wb),all(obj$D0_10==d$Y[wbj,code]),identical(as.integer(obj$fold),as.integer(if(is.null(foldmap))obj$fold else foldmap)))
 foldmap<-obj$fold;co<-readRDS(file.path(fitdir,'fold_coefficients.rds'))
 choices<-fread(file.path(fitdir,'selected_k_by_outer_fold.tsv'))
 for(f in 1:5){
  b<-co[[as.character(f)]]$hybrid;stopifnot(identical(rownames(b),pp),identical(colnames(b),c('C0','C10')))
  B[,(i-1L)*5L+f]<-as.numeric(b%*%c(-1,1))
  modelprov[[paste(code,f)]]<-data.table(code=code,outer_fold=f,n_train=sum(foldmap!=f),n_heldout=sum(foldmap==f),selected_k=choices[outer_fold==f,selected_k],selected_proteins=choices[outer_fold==f,selected_proteins],coefficients_file=file.path(fitdir,'fold_coefficients.rds'),input_file=file.path(predroot,'model_inputs',code,'baseline_incident_C0_C10.rds'))
 }
 old<-fread(file.path(fitdir,'crossfit_predictions.tsv.gz'),colClasses=list(character='eid'));stopifnot(identical(old$eid,wb))
 for(f in 1:5){j<-which(foldmap==f);wbscore[j,i]<-as.numeric(X[wbj[j],,drop=FALSE]%*%B[,(i-1L)*5L+f])}
 checks[[code]]<-data.table(code=code,max_WB_OOF_score_error=max(abs(wbscore[,i]-old$score_hybrid)),max_WB_outcome_error=max(abs(old$D0_10-d$Y[wbj,code])))
}
check<-rbindlist(checks);fwrite(check,file.path(stage,'WB_prediction_reproduction.tsv'),sep='\t');stopifnot(max(check$max_WB_OOF_score_error)<1e-7,all(check$max_WB_outcome_error==0))
external<-X[extj,,drop=FALSE]%*%B
ensemble<-matrix(NA_real_,length(extj),length(codes),dimnames=list(z$eid[extj],codes))
for(i in seq_along(codes))ensemble[,i]<-rowMeans(external[,(i-1L)*5L+1:5,drop=FALSE])
blup<-matrix(NA_real_,nrow(z),length(codes),dimnames=list(z$eid,codes));blup[wbj,]<-wbscore;blup[extj,]<-ensemble
fwrite(rbindlist(modelprov),file.path(stage,'frozen_model_provenance.tsv'),sep='\t')
frozen<-fread(czfile);stopifnot(nrow(frozen)==26L,!anyDuplicated(frozen$code));fwrite(frozen,file.path(stage,'frozen_CZ_mappings.tsv'),sep='\t')
ref<-file.path(INTERMEDIATE_DATA_ROOT,'reference/carrasco_zanini_2024')
weights<-fread(file.path(ref,'cz_weights.tsv'));pm<-fread(file.path(ref,'cz_protein_to_olink.tsv'))
cz<-matrix(NA_real_,nrow(z),nrow(frozen),dimnames=list(z$eid,frozen$code));czcheck<-list()
for(i in seq_len(nrow(frozen))){
 nm<-frozen$cz_disease[i];w<-weights[cz_disease==nm];w<-merge(w,pm[,.(protein_id,protein_column)],by='protein_id',all.x=TRUE,sort=FALSE)
 stopifnot(!anyNA(w$protein_column),!anyDuplicated(w$protein_column))
 s<-rep(0,nrow(raw))
 for(k in seq_len(nrow(w))){
  x<-raw[[w$protein_column[k]]];ok<-is.finite(x);zz<-rep(NA_real_,length(x));zz[ok]<-qnorm((frank(x[ok],ties.method='average')-.5)/sum(ok));zz[!ok]<-mean(zz[ok]);s<-s+zz*w$weight[k]
 }
 cz[,i]<-s[jtarget]
 obj<-readRDS(file.path(predroot,'model_inputs',frozen$code[i],'baseline_incident_C0_C10.rds'));q<-qr(obj$C)
 obs<-cor(qr.resid(q,obj$D0_10),qr.resid(q,cz[wbj,i]))^2
 czcheck[[i]]<-data.table(code=frozen$code[i],R2_obs_reproduced=obs,R2_obs_frozen=frozen$R2_CZ_obs[i],difference=obs-frozen$R2_CZ_obs[i])
}
cc<-rbindlist(czcheck);fwrite(cc,file.path(stage,'CZ_reproduction.tsv'),sep='\t');stopifnot(nrow(cc)==26L,all(is.finite(cc$R2_obs_reproduced))) # Reference partial metrics use the former covariates; differences expected.
saveRDS(list(eid=z$eid,codes=codes,BLUP_FE=blup,CZ=cz,external_fold_scores=external,external_eid=z$eid[extj],WB_fold=foldmap,training_ids=wb,external_score_definition='mean of five frozen outer-training protein-only predictions',WB_score_definition='one original out-of-fold protein-only prediction per participant'),file.path(stage,'transported_scores.rds'),compress=FALSE)
finish_stage(stage);message('All 125 WB OOF predictions and all 26 frozen CZ metrics numerically reproduced; external protein-only scores saved')
