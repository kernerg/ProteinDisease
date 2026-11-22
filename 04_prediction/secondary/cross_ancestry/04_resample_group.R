#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table));setDTthreads(1)
stopifnot(nzchar(Sys.getenv('SLURM_JOB_ID')),grepl('^compute-',Sys.info()[['nodename']]))
a<-commandArgs(TRUE);out<-a[1];gi<-as.integer(a[2]);B<-if(length(a)>2)as.integer(a[3])else 1000L;P<-if(length(a)>3)as.integer(a[4])else 500L
here<-dirname(normalizePath(sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])));source(file.path(here,'transport_helpers.R'))
source(file.path(here,'efficient_metrics.R'))
g<-primary_groups[gi];stage<-file.path(out,'resampling',g);if(dir.exists(stage))stop('Refusing to overwrite ',stage);dir.create(stage,recursive=TRUE)
stopifnot(file.exists(file.path(out,'evaluation/COMPLETE')))
d<-readRDS(file.path(out,'evaluation',paste0(g,'.rds')))
N<-nrow(d$Y);K<-ncol(d$Y);codes<-colnames(d$Y)
o<-array(NA_real_,c(B,K,2L),dimnames=list(NULL,codes,c('BLUP_FE','CZ')))
random_o<-o;random_cases<-matrix(NA_real_,B,K,dimnames=list(NULL,codes))
r<-adj<-nc<-matrix(NA_real_,B,K,dimnames=list(NULL,codes));bad<-data.table(draw=integer(),reason=character())
prepared<-prepare_frequency_metrics(d$Y,d$BLUP_FE,d$CZ,d$C)
equivalence<-list()
set.seed(20261103L+gi*10000L)
for(b in seq_len(B)){
 ix<-sample.int(N,N,replace=TRUE)
 w<-tabulate(ix,nbins=N)
 mt<-tryCatch(frequency_metrics(prepared,w),error=function(e)e)
 if(inherits(mt,'error')){
  bad<-rbind(bad,data.table(draw=b,reason=conditionMessage(mt)));next
 }
 o[b,,]<-mt$r2;r[b,]<-mt$r[,1];adj[b,]<-mt$adjustment;nc[b,]<-mt$n_cases
 if(!is.null(d$nonprioritized)){
  ri<-ix[d$nonprioritized[ix]]
  rb<-frequency_metrics(prepared,w*as.numeric(d$nonprioritized))
  random_o[b,,]<-rb$r2;random_cases[b,]<-rb$n_cases
 }
 if(b==1L){
  for(subset in c(FALSE,TRUE)){
   jj<-if(subset)ri else ix;fast<-if(subset)rb else mt
   ref<-compute_all_metrics(d$Y[jj,,drop=FALSE],d$BLUP_FE[jj,,drop=FALSE],subset_design(d$C,jj));rc<-compute_all_metrics(d$Y[jj,,drop=FALSE],d$CZ[jj,,drop=FALSE],subset_design(d$C,jj))
   err<-max(abs(c(ref$r2-fast$r2[,1],rc$r2-fast$r2[,2],ref$adjustment-fast$adjustment)),na.rm=TRUE)
   stopifnot(err<1e-9,max(abs(ref$n_cases-fast$n_cases))==0)
   equivalence[[as.character(subset)]]<-data.table(group=g,nonprioritized=subset,max_metric_difference=err)
  }
  fwrite(rbindlist(equivalence),file.path(stage,'first_draw_QR_equivalence.tsv'),sep='\t')
 }
 if(b%%100L==0L)message(g,': participant bootstrap ',b,'/',B)
}
null<-array(NA_real_,c(P,K,2L),dimnames=list(NULL,codes,c('BLUP_FE','CZ')))
rm(prepared);gc()
if(g!='White_British_22006'&&P>0L){
 sb<-sc<-matrix(NA_real_,N,K,dimnames=dimnames(d$BLUP_FE));for(i in seq_len(K)){q<-qr(d$C[[codes[i]]]);sb[,i]<-qr.resid(q,d$BLUP_FE[,i]);if(all(is.finite(d$CZ[,i])))sc[,i]<-qr.resid(q,d$CZ[,i])}
 for(p in seq_len(P)){
  ix<-sample.int(N,N,replace=FALSE)
  null[p,,1]<-compute_all_metrics(d$Y,sb[ix,,drop=FALSE],d$C)$r2
  null[p,,2]<-compute_all_metrics(d$Y,sc[ix,,drop=FALSE],d$C)$r2
 }
}
saveRDS(list(group=g,observed_R2=o,nonprioritized_observed_R2=random_o,nonprioritized_cases=random_cases,phenotype_variance_adjustment=adj,n_cases=nc,BLUP_partial_r=r,null_observed_R2=null,B=B,P=if(g=='White_British_22006')0L else P,seed=20261103L+gi*10000L,bootstrap_definition='Shared IID participant draws across diseases and paired scores; covariate adjustment refitted each draw; group threshold calibration held fixed; conditional on frozen WB models and point calibration; original disease inclusion sets fixed. Nonprioritized sensitivity filters the same bootstrap draws on field 30903 !=1.',null_definition='Shared row permutations of covariate-residualized score matrices within group, reprojected on ordinary covariates; approximate residual-exchangeability sensitivity; not a proof of exchangeability'),file.path(stage,'replicates.rds'),compress=FALSE)
fwrite(bad,file.path(stage,'failed_draws.tsv'),sep='\t');writeLines(as.character(Sys.time()),file.path(stage,'COMPLETE'))
