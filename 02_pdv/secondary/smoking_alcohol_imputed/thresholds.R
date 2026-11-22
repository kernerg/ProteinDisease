#!/usr/bin/env Rscript
# Refit covariate-only liability models on the frozen, imputed design.
# Save threshold fits so PDV workers reuse rather than recalibrate the full model.
args<-commandArgs(TRUE);stopifnot(length(args)==1L)
e<-new.env();sys.source(args[1],e);s<-e$settings
source(s$shared_helpers);load_backend(s)
a<-readRDS(s$analysis_bundle);m<-fread(s$medication_members,data.table=FALSE)
root<-s$output_directory;dir.create(file.path(root,'threshold_fits'),showWarnings=FALSE)
rows<-list();shares<-list();flags<-list()
input_md5<-unname(tools::md5sum(s$analysis_bundle))
for(cd in a$codes) {
 raw<-a$Y[[cd]];d<-expanded_design(a,m,cd);C<-d$C
 clinical<-grepl('^(AGE|AGE2|BMI)$|^SEX|^SMOKING_STATUS|^ALCOHOL_DRINKER_STATUS|^target_',colnames(C))|apply(C,2,function(x)all(x==1))
 linear<-fit_age_linear_temporal_model(raw[,1],raw[,2],raw[,3],C[,'AGE'])
 path<-file.path(root,'threshold_fits',paste0(cd,'.rds'))
 if(file.exists(path)) {
  fit<-readRDS(path);stopifnot(identical(fit$columns,colnames(C)),identical(fit$input_md5,input_md5))
 } else {
  full<-fit_age_quadratic_threshold(raw,C,d$age_center,linear)
  clinical_fit<-fit_age_quadratic_threshold(raw,C[,clinical,drop=FALSE],d$age_center,linear)
  fit<-list(full=full,clinical=clinical_fit,linear=linear,columns=colnames(C),input_md5=input_md5)
  saveRDS(fit,path,compress=FALSE)
 }
 for(model in c('full','clinical')) {
  f<-fit[[model]];v<-colMeans(sweep(f$b,2,colMeans(f$b),'-')^2)
  rows[[paste(cd,model)]]<-data.table(code=cd,design=model,year=c(0,5,10),CPDV=v/(1+v),index_variance=v,n_incident=sum(raw[,3]-raw[,1]),nll=f$nll)
 }
 z<-index_shares(fit$full$b,C,exposure_groups(C));z[,`:=`(code=cd,n_incident=sum(raw[,3]-raw[,1]))];shares[[cd]]<-z
 # Imputation fixes missing-category separation, not necessarily separation in
 # sex-specific diseases or rare medication groups. Record these independently.
 any_case<-raw[,3]==1
 binary<-which(vapply(seq_len(ncol(C)),function(j)all(C[,j]%in%c(0,1))&&!all(C[,j]==1),logical(1)))
 for(j in binary)for(level in 0:1) {
  keep<-C[,j]==level
  if(any(keep)&&sum(any_case[keep])==0)flags[[length(flags)+1L]]<-data.table(code=cd,term=colnames(C)[j],level=level,N=sum(keep),n_cases=0L)
 }
 message('Thresholds complete: ',cd)
}
r<-rbindlist(rows);stopifnot(nrow(r)==750L,!anyDuplicated(r[,.(code,design,year)]))
fwrite(r,file.path(root,'CPDV_disease.tsv'),sep='\t')
fwrite(rbindlist(shares),file.path(root,'covariate_contributions.tsv'),sep='\t')
fwrite(if(length(flags))rbindlist(flags)else data.table(code=character(),term=character(),level=integer(),N=integer(),n_cases=integer()),file.path(root,'zero_case_categories.tsv'),sep='\t')
matched<-fread(s$matched_diseases)$code
summarize<-function(x)x[,.(n_diseases=.N,CPDV=weighted.mean(CPDV,n_incident)),by=.(design,year)]
w<-rbindlist(list(all_125=summarize(r),matched_26=summarize(r[code%in%matched])),idcol='disease_set')
fwrite(w,file.path(root,'CPDV_weighted.tsv'),sep='\t')
writeLines('125 imputed-design full and clinical threshold fits saved; review zero-case category audit',file.path(root,'THRESHOLDS_COMPLETE'))
print(w)
