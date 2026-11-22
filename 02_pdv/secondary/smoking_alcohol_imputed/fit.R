#!/usr/bin/env Rscript
# Fit the full imputed design and three exposure-omission sensitivities.
# All four models use the same participants and original measured proteome.
args<-commandArgs(TRUE);stopifnot(length(args)==2L)
e<-new.env();sys.source(args[1],e);s<-e$settings;cd<-args[2]
source(s$shared_helpers);load_backend(s)
if(!is.null(s$geometry_cache_helpers))source(s$geometry_cache_helpers)
a<-readRDS(s$analysis_bundle);stopifnot(cd%in%a$codes)
m<-fread(s$medication_members,data.table=FALSE);d<-expanded_design(a,m,cd)
C<-d$C;raw<-a$Y[[cd]];Y<-cbind(D0_10=raw[,3]-raw[,1],C0=raw[,1])
root<-s$output_directory;out<-file.path(root,'pdv_fits');dir.create(out,showWarnings=FALSE)
groups<-c(list(full=character()),exposure_groups(C));paths<-file.path(out,paste0(cd,'_',names(groups),'.tsv'))
if(all(file.exists(paths)))quit(save='no')
q<-readRDS(file.path(root,'threshold_fits',paste0(cd,'.rds')))
X<-readRDS(a$d$files$canonical_X);F<-X[a$d$canonical_row_index,,drop=FALSE]/sqrt(a$d$full_kernel_denominator);rm(X);gc()
for(k in seq_along(groups)) {
 if(file.exists(paths[k]))next
 design<-C[,setdiff(colnames(C),groups[[k]]),drop=FALSE]
 calibration<-if(names(groups)[k]=='full')q$full else fit_age_quadratic_threshold(raw,design,d$age_center,q$linear)
 factor<-subset(interval_factors(raw,calibration$b),interval=='full')$factor
 cache<-if(!is.null(s$geometry_cache_directory)&&!any(grepl('^target_',colnames(C))))file.path(s$geometry_cache_directory,paste0('imputed_',names(groups)[k],'.rds'))else NULL
  g<-if(exists('protein_geometry_or_cache',mode='function'))protein_geometry_or_cache(F,design,a,cache)else geometry(F,design)
  f<-fit_one(g,Y,factor,g$ne)
 index_variance<-mean((calibration$b[,1]-mean(calibration$b[,1]))^2)
 r<-data.table(code=cd,design=names(groups)[k],N=nrow(C),n_incident=sum(Y[,1]),PDV=f$H,
  CPDV=index_variance/(1+index_variance),protein_total_liability_share=f$H/(1+index_variance),
  factor=factor,fit_ok=f$fit$fit_ok,nll=f$fit$nll,n_covariates=ncol(design))
 fwrite(r,paste0(paths[k],'.tmp'),sep='\t');stopifnot(file.rename(paste0(paths[k],'.tmp'),paths[k]))
 saveRDS(list(fit=f$fit,columns=colnames(design),calibration=calibration,input_md5=q$input_md5),sub('[.]tsv$','.rds',paths[k]))
 rm(g,f,calibration);gc();message('PDV complete: ',cd,' ',names(groups)[k])
}
