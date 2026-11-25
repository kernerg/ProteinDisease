#!/usr/bin/env Rscript
# Nested outer-fold benchmark using frozen, correctly matched outer-fold protein coefficients.
# All fitting and resampling must run in a Slurm allocation.
suppressPackageStartupMessages(library(data.table))
stopifnot(nzchar(Sys.getenv('SLURM_JOB_ID')))
a<-commandArgs(TRUE);stopifnot(length(a)==2);source(a[1]);code<-a[2]
cfg<-as.list(environment());root<-file.path(PREDICTION_PRIMARY_ROOT,'03_baseline_augmented_prediction');out<-file.path(root,'fits',code);dir.create(out,recursive=TRUE,showWarnings=FALSE)
source(file.path(PACKAGE_ROOT,'core/input/baseline_incident_C0_C10_data.R'))
d<-load_baseline_incident_C0_C10_data(cfg,code,load_proteome=TRUE);C<-d$C;X<-d$X;y<-d$D0_10;fold<-d$fold;N<-length(y)
# Keep only the shared clinical baseline; blood-cell PCs remain nuisance adjustments in the frozen protein fits.
bcols<-grepl('^(AGE|BMI)$|^SEX|^SMOKING_STATUS|^ALCOHOL_DRINKER_STATUS',colnames(C))|apply(C,2,function(z)all(z==1))
B<-C[,bcols,drop=FALSE];stopifnot(all(c('AGE','BMI')%in%colnames(B)),any(grepl('SEX',colnames(B))),any(grepl('SMOKING_STATUS',colnames(B))),any(grepl('ALCOHOL_DRINKER_STATUS',colnames(B))),!any(grepl('BLOOD_PC',colnames(B))))
fdir<-file.path(PREDICTION_HYBRID_PRIMARY_ROOT,'fits',code);coef<-readRDS(file.path(fdir,'fold_coefficients.rds'));old<-fread(file.path(fdir,'crossfit_predictions.tsv.gz'));j<-match(d$eid,as.character(old$eid));stopifnot(!anyNA(j),identical(as.integer(old$fold[j]),as.integer(fold)))
# Published sparse protein weights stay frozen; select among alternative matched scores using training data only.
sroot<-file.path(Sys.getenv('PD_RUN_ROOT'),'04_prediction/secondary/published_sparse_scores/model_level');stopifnot(dir.exists(sroot));sfiles<-list.files(sroot,pattern='^score_[0-9]+\\.rds$',full.names=TRUE);slist<-lapply(sfiles,readRDS);slist<-Filter(function(z)identical(as.character(z$code),code),slist)
S<-if(length(slist))sapply(slist,function(z){jj<-match(d$eid,as.character(z$eid));stopifnot(!anyNA(jj));as.numeric(z$score[jj])})else NULL
if(!is.null(S)){S<-matrix(S,nrow=N);colnames(S)<-vapply(slist,function(z)z$cz_disease,character(1))}
methods<-c('baseline','baseline_BLUP','baseline_HYBRID',if(length(slist))'baseline_sparse')
pred<-matrix(NA_real_,N,length(methods),dimnames=list(NULL,methods));fits<-list();checks<-list()
ols<-function(A,b){q<-qr(A);bb<-qr.coef(q,b);bb[is.na(bb)]<-0;list(beta=bb,rank=q$rank)}
for(f in sort(unique(fold))){
 tr<-which(fold!=f);te<-which(fold==f);bb<-ols(B[tr,,drop=FALSE],y[tr]);pred[te,'baseline']<-drop(B[te,,drop=FALSE]%*%bb$beta)
 fits[[paste0(f,'_baseline')]]<-list(beta=bb$beta,columns=colnames(B),n_train=length(tr),n_test=length(te))
 for(m in c('BLUP','HYBRID')){
  key<-if(m=='BLUP')'full' else 'hybrid';bc<-coef[[as.character(f)]][[key]];stopifnot(is.matrix(bc),nrow(bc)==ncol(X),ncol(bc)==2L)
  if(!is.null(rownames(bc)))stopifnot(identical(rownames(bc),colnames(X)))
  protein<-drop(X%*%(bc[,2]-bc[,1]));expected<-old[[if(m=='BLUP')'score_full_unbounded' else 'score_hybrid']][j][te];err<-max(abs(protein[te]-expected));stopifnot(err<1e-8)
  A<-cbind(B,protein_score=protein);fit<-ols(A[tr,,drop=FALSE],y[tr]);pred[te,paste0('baseline_',m)]<-drop(A[te,,drop=FALSE]%*%fit$beta)
  fits[[paste0(f,'_',m)]]<-list(beta=fit$beta,columns=colnames(A),rank=fit$rank,n_train=length(tr),n_test=length(te),protein_coefficient_source=file.path(fdir,'fold_coefficients.rds'))
  checks[[paste0(f,'_',m)]]<-data.table(code,fold=f,method=m,max_saved_score_error=err,protein_calibration_slope=tail(fit$beta,1))
 }
 if(length(slist)){
  cand<-lapply(seq_len(ncol(S)),function(k){A<-cbind(B,protein_score=S[,k]);fit<-ols(A[tr,,drop=FALSE],y[tr]);list(fit=fit,train_MSE=mean((y[tr]-A[tr,,drop=FALSE]%*%fit$beta)^2),test=drop(A[te,,drop=FALSE]%*%fit$beta))})
  k<-which.min(vapply(cand,function(z)z$train_MSE,numeric(1)));pred[te,'baseline_sparse']<-cand[[k]]$test
  fits[[paste0(f,'_sparse')]]<-list(beta=cand[[k]]$fit$beta,selected_published_model=colnames(S)[k],n_candidates=ncol(S),selection='outer training MSE only')
 }
}
stopifnot(all(is.finite(pred)))
fwrite(data.table(code,eid=d$eid,fold,y,as.data.table(pred)),file.path(out,'crossfit_predictions.tsv.gz'),sep='\t');saveRDS(fits,file.path(out,'training_fits.rds'));fwrite(rbindlist(checks),file.path(out,'validation.tsv'),sep='\t')
# Total R², not partial R²: no outcome/score residualization at evaluation.
# Keep all three existing maps explicitly; panel c uses the paper's all-fixed-effect map.
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'shared/marginal_interval_prediction.R'))
sc<-data.table(liability_model='marginal_total',
 scale=marginal_interval_prediction_multiplier(sum(d$Y_cumulative[,'C0']),sum(y),N),
 scale_valid=TRUE)

calc<-function(w){sw<-sum(w);my<-sum(w*y)/sw;vy<-sum(w*y*y)/sw-my^2;ps<-drop(crossprod(w,pred))/sw;vs<-drop(crossprod(w,pred^2))/sw-ps^2;cv<-drop(crossprod(w,pred*y))/sw-ps*my;r<-cv/sqrt(vy*vs);data.table(method=methods,R2_observed=r*r,signed_r=r,MSE_R2=1-drop(crossprod(w,(pred-y)^2))/sw/vy,n_incident=sum(w*y))}
p<-calc(rep(1,N));p[,`:=`(code=code,n=N)];p[,join_key:=1L];sc[,join_key:=1L];p<-merge(p,sc,by='join_key',allow.cartesian=TRUE);p[,join_key:=NULL];p[,R2_liability:=R2_observed*scale];fwrite(p,file.path(out,'point_estimates.tsv'),sep='\t')
set.seed(20261016L);draws<-vector('list',1000L)
for(b in seq_len(1000L)){w<-tabulate(sample.int(N,N,replace=TRUE),nbins=N);draws[[b]]<-calc(w)[,`:=`(replicate=b,code=code)]}
reps<-rbindlist(draws);reps[,join_key:=1L];reps<-merge(reps,sc,by='join_key',allow.cartesian=TRUE);reps[,join_key:=NULL];reps[,R2_liability:=R2_observed*scale];fwrite(reps,file.path(out,'bootstrap_replicates.tsv.gz'),sep='\t')
writeLines(c(paste0('clinical_baseline=',paste(colnames(B),collapse=';')),'target=C10-C0, identical participant cohort and outer folds to existing primary prediction','augmentation=outer-training OLS of incident status on clinical baseline and one frozen protein score; applied only to outer held-out participants','BLUP/HYBRID training protein scores reconstructed from matching outer-fold coefficients; never use pooled OOF training scores','existing protein selection and fits retained, including their canonical blood-cell-PC nuisance adjustments','sparse weights frozen; alternative matched published models selected within outer training only','metric=pooled held-out squared Pearson correlation without covariate residualization; MSE-based R2 also reported','liability=marginal interval transformation for total predictions including the clinical baseline','bootstrap=1000 common participant draws; conditional on all fitted outer models and liability mappings; no retraining','no clipping of predictions or R2'),file.path(out,'provenance.txt'))
print(p);message('DONE ',code)
