suppressPackageStartupMessages(library(data.table))
root<-'06_temporal/secondary/interval_prediction';codes<-readLines(file.path(root,'codes.txt'))
cd<-codes[as.integer(Sys.getenv('SLURM_ARRAY_TASK_ID'))]
a<-readRDS(Sys.getenv("PD_ANALYSIS_BUNDLE"))
o<-readRDS(file.path(root,'summaries',paste0(cd,'_paired_predictions.rds')))
stopifnot(identical(as.character(a$eid),as.character(o$eid)),all(vapply(o$predictions,function(x)all(is.finite(x)),logical(1))))
C<-qr.Q(qr(o$C));q<-ncol(C);Y<-cbind(o$targets$early,o$targets$late)
S<-cbind(o$predictions$early,o$predictions$late)
M<-cbind(C,Y,S);total<-crossprod(M);blocks<-lapply(1:50,function(b)crossprod(M[a$group==b,,drop=FALSE]))
rows<-list()
for(b in 0:50){
 keep<-which(b==0L|a$group!=b);n<-length(keep)
 W<-if(b==0L)total else total-blocks[[b]]
 A<-W[1:q,1:q,drop=FALSE];B<-W[1:q,-(1:q),drop=FALSE]
 Ainv<-tryCatch(chol2inv(chol(A)),error=function(e){v<-eigen(A,symmetric=TRUE);ok<-v$values>max(v$values)*q*.Machine$double.eps;tcrossprod(sweep(v$vectors[,ok,drop=FALSE],2,sqrt(v$values[ok]),'/'))})
 V<-W[-(1:q),-(1:q),drop=FALSE]-t(B)%*%Ainv%*%B
 stopifnot(V[1,1]>0,V[2,2]>0)
 scale<-fread(file.path('02_pdv/primary/disease_fits',sprintf('%s_%02d.tsv',cd,b)))
 pe<-fread(file.path('06_temporal/primary/interval_components',sprintf('%s_%02d.tsv',cd,b)))
 nc<-sum(Y[keep,,drop=FALSE]);stopifnot(nc==pe$n_incident,nc==scale$n_incident)
 ae<-scale$early_factor*V[1,1]/n;al<-scale$late_factor*V[2,2]/n
 for(j in 1:2){
  re<-if(V[2+j,2+j]<=1e-20)0 else V[1,2+j]^2/(V[1,1]*V[2+j,2+j])
  rl<-if(V[4+j,4+j]<=1e-20)0 else V[2,4+j]^2/(V[2,2]*V[4+j,4+j])
  if(b==0L){
   rr<-function(y,s)cor(qr.resid(qr(o$C),y),qr.resid(qr(o$C),s))^2
   stopifnot(abs(re-rr(Y[,1],S[,j]))<1e-8,abs(rl-rr(Y[,2],S[,j+2]))<1e-8)
   point<-fread(file.path(root,'summaries',paste0(cd,'.tsv')))
   stopifnot(abs(re*ae-point[training_window=='early'&evaluation_window=='early'&method==c('BLUP','hybrid')[j],R2_liability])<1e-8,
    abs(rl*al-point[training_window=='late'&evaluation_window=='late'&method==c('BLUP','hybrid')[j],R2_liability])<1e-8)
  }
  rows[[length(rows)+1L]]<-data.table(code=cd,replicate=b,method=c('BLUP','hybrid')[j],weight=nc,
   PDV_early=pe$early,PDV_late=pe$late,R2_early=re*ae,R2_late=rl*al,
   R2_early_observed=re,R2_late_observed=rl,scale_early=ae,scale_late=al)
 }
}
dir.create(file.path(root,'jackknife'),showWarnings=FALSE)
fwrite(rbindlist(rows),file.path(root,'jackknife',paste0(cd,'.tsv')),sep='\t')
