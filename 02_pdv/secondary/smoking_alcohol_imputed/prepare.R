#!/usr/bin/env Rscript
# Impute the two categorical covariates without using any disease outcomes.
# SourceData remains unchanged; the new bundle is private intermediate output.
suppressPackageStartupMessages(library(data.table))
args<-commandArgs(TRUE);stopifnot(length(args)==2L)
a<-readRDS(args[1]);root<-args[2];dir.create(root,recursive=TRUE,showWarnings=FALSE)
stopifnot(length(a$eid)==31082L,nrow(a$C)==31082L)
original<-a$C;replacement<-list();audit<-list();membership<-list()
for(prefix in c('SMOKING_STATUS','ALCOHOL_DRINKER_STATUS')) {
 columns<-paste0(prefix,0:2);stopifnot(all(columns%in%colnames(original)))
 indicators<-original[,columns,drop=FALSE]
 stopifnot(all(indicators%in%c(0,1)),all(rowSums(indicators)%in%0:1))
 missing<-rowSums(indicators)==0
 status<-max.col(indicators,ties.method='first')-1L
 observed<-tabulate(status[!missing]+1L,nbins=3L)
 mode<-which.max(observed)-1L
 status[missing]<-mode
 # Use the modal category as the reference. Two dummies encode all three
 # observed categories, with no separate dummy for missing responses.
 levels<-setdiff(0:2,mode)
 mat<-sapply(levels,function(k)as.numeric(status==k))
 colnames(mat)<-paste0(prefix,levels)
 replacement[[prefix]]<-mat
 audit[[prefix]]<-data.table(variable=prefix,N=length(status),n_imputed=sum(missing),modal_category=mode,
  observed_category_0=observed[1],observed_category_1=observed[2],observed_category_2=observed[3])
 membership[[prefix]]<-missing
}
other<-!grepl('^(SMOKING_STATUS|ALCOHOL_DRINKER_STATUS)',colnames(original))
a$C<-cbind(original[,other,drop=FALSE],replacement[[1]],replacement[[2]])
stopifnot(qr(a$C)$rank==ncol(a$C),all(is.finite(a$C)),identical(original[,other,drop=FALSE],a$C[,colnames(original)[other],drop=FALSE]))
# Cached calibration multipliers from the old design must never be reused.
a$registry<-NULL
saveRDS(a,file.path(root,'imputed_inputs.rds'),compress=FALSE)
fwrite(rbindlist(audit),file.path(root,'imputation_audit.tsv'),sep='\t')
# Participant indicators stay private in the approved O2 results directory.
saveRDS(list(eid=a$eid,imputed=membership,source_md5=tools::md5sum(args[1]),method='Outcome-independent, cohort-wide modal imputation; modal reference category'),file.path(root,'imputation_provenance.rds'))
writeLines(c(paste('N',length(a$eid)),paste('unique participants imputed',sum(Reduce('|',membership)))),file.path(root,'PREPARATION_COMPLETE'))
print(rbindlist(audit))
