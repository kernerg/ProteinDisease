suppressPackageStartupMessages(library(data.table));stopifnot(nzchar(Sys.getenv('SLURM_JOB_ID')))
base<-Sys.getenv("PD_RUN_ROOT");setwd(base)
code<-c('I10','I20','I50','J44','M10')[as.integer(Sys.getenv('SLURM_ARRAY_TASK_ID'))]
stopifnot(!is.na(code));R<-file.path(base,'04_prediction/secondary/external_scores');out<-file.path(R,'fits',code);dir.create(out,recursive=TRUE,showWarnings=FALSE)
if (file.exists(file.path(out, "MARGINAL_CLINICAL_COMPLETE"))) quit(save = "no")
source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT"), "shared/marginal_interval_prediction.R"))
PACKAGE_ROOT<-Sys.getenv("CANONICAL_PAPER_ROOT");source(file.path(PACKAGE_ROOT,'config.R'))
o<-readRDS(file.path(base,'04_prediction/primary/crossfit/model_inputs',code,'baseline_incident_C0_C10.rds'))
X0<-readRDS(o$canonical_X);X<-X0[o$canonical_row_index,,drop=FALSE];rm(X0);gc()
C<-o$C;y<-o$D0_10;fold<-as.integer(o$fold);N<-length(y)
d<-list(Y_cumulative=o$Y_cumulative,full_kernel_denominator=o$kernel_denominator,eid=o$eid)
SHARED_FULL_PROTEOME_FOLD_SPECTRA_ROOT<-file.path(base,'shared/intermediates/fold_spectra',code)
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'), '04_prediction/secondary/external_scores/inner_scores.R'))
p<-fread(file.path(base,'04_prediction/primary/crossfit/fits',code,'crossfit_predictions.tsv.gz'),colClasses=list(character='eid'))
oldroot<-file.path(Sys.getenv('PD_EXPANDED_REFERENCE_ROOT', unset=file.path(Sys.getenv("PD_SOURCE_ROOT"), "intermediate/expanded_release/reference_inputs")), 'external_scores')
old<-fread(file.path(oldroot,paste0(code,'_predictions.tsv.gz')),colClasses=list(character='eid'))
stopifnot(identical(as.character(o$eid),p$eid),identical(p$eid,old$eid),all(p$D0_10==y),all(old$y==y),all(p$fold==fold),all(old$fold==fold))
oldtab<-fread(file.path(oldroot,'results_with_se.tsv'));stopifnot(all(oldtab[oldtab$code==code]$n_sparse_candidates==1L))
G<-old$PRS;S<-old$Sparse_PrRS;H<-p$score_hybrid
bc<-grepl('^(AGE|AGE2|BMI)$|^SEX|^SMOKING_STATUS|^ALCOHOL_DRINKER_STATUS|^target_',colnames(C))|apply(C,2,function(v)all(v==1));B<-C[,bc,drop=FALSE]
stopifnot(all(c('AGE','AGE2','BMI')%in%colnames(B)))
methods<-c('PRS','Sparse_PrRS','Hybrid_PrRS','PRS_Sparse','PRS_Hybrid','Clinical_PRS','Clinical_PRS_Sparse','Clinical_PRS_Hybrid')
pred<-matrix(NA_real_,N,length(methods),dimnames=list(NULL,methods));pred[,1:3]<-cbind(G,S,H)
ols<-function(A,b){z<-qr.coef(qr(A),b);z[is.na(z)]<-0;z}
fits<-list()
for(f in 1:5){tr<-which(fold!=f);te<-which(fold==f);inn<-inner_for_outer(f)$scores[,'HYBRID']
 stopifnot(all(is.finite(inn[tr])),all(is.na(inn[te])))
 for(nm in c('PRS_Sparse','PRS_Hybrid')){s<-if(nm=='PRS_Sparse')S else inn;t<-if(nm=='PRS_Sparse')S else H
 A<-cbind(C[tr,,drop=FALSE],PRS=G[tr],protein=s[tr]);b<-ols(A,y[tr]);pred[te,nm]<-G[te]*b[ncol(A)-1L]+t[te]*b[ncol(A)]
 fits[[paste(f,nm)]]<-data.table(code=code,fold=f,method=nm,term=colnames(A),beta=b)}
 for(nm in c('Clinical_PRS','Clinical_PRS_Sparse','Clinical_PRS_Hybrid')){
 A<-cbind(B[tr,,drop=FALSE],PRS=G[tr]);T<-cbind(B[te,,drop=FALSE],PRS=G[te]);v<-y[tr];add<-rep(0,length(te))
 if(nm=='Clinical_PRS_Sparse'){A<-cbind(A,protein=S[tr]);T<-cbind(T,protein=S[te])}
 if(nm=='Clinical_PRS_Hybrid'){v<-v-inn[tr];add<-H[te]}
 b<-ols(A,v);pred[te,nm]<-drop(T%*%b)+add;fits[[paste(f,nm)]]<-data.table(code=code,fold=f,method=nm,term=colnames(A),beta=b)
 }
}
stopifnot(all(is.finite(pred)));qrC<-qr(C);yr<-qr.resid(qrC,y);sr<-qr.resid(qrC,pred);clinical<-grepl('^Clinical',methods);sr[,clinical]<-scale(pred[,clinical,drop=FALSE],center=TRUE,scale=FALSE)
# Covariate-adjusted protein/genetic scores versus baseline-inclusive clinical totals.
Y<-matrix(yr,N,length(methods));Y[,clinical]<-y-mean(y)
fac<-o$liability_scale;ref<-fread(file.path(base,'02_pdv/primary/disease_fits',paste0(code,'_00.tsv')))
stopifnot(abs(fac-ref$full_factor*mean(yr^2))<1e-10)
# Evaluate clinical-inclusive scores on the marginal scale. The other
# methods use partial correlations and retain their conditional multiplier.
multiplier <- rep(fac, length(methods))
multiplier[clinical] <- marginal_interval_prediction_multiplier(sum(o$Y_cumulative[, 1]), sum(y), N)

calc<-function(w){sw<-sum(w);my<-drop(crossprod(w,Y))/sw;ms<-drop(crossprod(w,sr))/sw;vy<-drop(crossprod(w,Y^2))/sw-my^2;vs<-drop(crossprod(w,sr^2))/sw-ms^2;cv<-drop(crossprod(w,Y*sr))/sw-my*ms
 data.table(code=code,method=methods,R2_observed=cv^2/(vy*vs),R2_liability=cv^2/(vy*vs)*multiplier,n_incident=sum(w*y),N=N,liability_multiplier=multiplier,liability_scale=ifelse(clinical,"total","residual"))}
pt<-calc(rep(1,N));fwrite(pt,file.path(out,'point_estimates.tsv'),sep='\t');fwrite(data.table(eid=o$eid,fold,y,as.data.table(pred)),file.path(out,'predictions.tsv.gz'),sep='\t');fwrite(rbindlist(fits),file.path(out,'combination_coefficients.tsv'),sep='\t')
set.seed(20261030);boot<-rbindlist(lapply(1:1000,function(b)calc(tabulate(sample.int(N,N,TRUE),N))[,replicate:=b]));fwrite(boot,file.path(out,'bootstrap.tsv.gz'),sep='\t')
writeLines(c('Expanded disease-specific covariates, including age squared and selected targeted medication classes, frozen before prediction.','Same five external PGS Catalog weights and frozen published sparse scores; no score or weight reselection.','Honest inner-held-out Hybrid predictions use an additional inner K-selection level; outer test outcomes excluded.','PRS+protein scores use trained linear combinations conditional on expanded covariates.','Clinical baseline includes age, age squared, BMI, sex, smoking, alcohol and disease-specific target medication classes; blood PCs remain nuisance adjustments for protein fitting.','Clinical+PRS+Hybrid retains native protein coefficient one, with baseline and PRS fitted to residual outcome using honest inner predictions. Clinical+PRS+sparse fits its protein slope.','Shared 1000 participant bootstrap draws conditional on scores, point residualization and the method-specific point liability multiplier.','Clinical-inclusive scores use marginal 0–10-year interval calibration; partial correlations retain conditional calibration.'),file.path(out,'PROVENANCE.txt'));writeLines('complete',file.path(out,'COMPLETE'))

writeLines("complete", file.path(out, "MARGINAL_CLINICAL_COMPLETE"))
