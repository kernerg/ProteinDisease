#!/usr/bin/env Rscript
# Fit two full-environment models per disease, using alternate named pollution
# definitions. The no-environment and smoking/alcohol-only comparators are
# reused from the imputed-covariate run, not fitted a second time here.
args<-commandArgs(TRUE);stopifnot(length(args)==2L)
here<-dirname(normalizePath(sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])))
source(file.path(here,'helpers.R'));s<-read_environment_settings(args[1]);cd<-args[2]
if(!is.null(s$geometry_cache_helpers))source(s$geometry_cache_helpers)
a<-readRDS(s$analysis_bundle);env<-readRDS(s$environment_design)
stopifnot(identical(env$eid,as.character(a$eid)),identical(env$source_bundle_md5,unname(tools::md5sum(s$analysis_bundle))),cd%in%a$codes)
m<-fread(s$medication_members,data.table=FALSE);d<-expanded_design(a,m,cd);raw<-a$Y[[cd]]
Y<-cbind(D0_10=raw[,3]-raw[,1],C0=raw[,1]);root<-s$output_directory
for(folder in c('disease_fits','covariate_shares','threshold_fits','zero_case_categories'))dir.create(file.path(root,folder),showWarnings=FALSE)
paths<-file.path(root,'disease_fits',paste0(cd,'_',c('PM10','PM25'),'.tsv'))
if(all(file.exists(paths)))quit(save='no')
# Canonical protein scaling and denominator are identical to the primary fit.
X<-readRDS(a$d$files$canonical_X);F<-X[a$d$canonical_row_index,,drop=FALSE]/sqrt(a$d$full_kernel_denominator);rm(X);gc()
linear<-fit_age_linear_temporal_model(raw[,1],raw[,2],raw[,3],d$C[,'AGE'])
for(definition in c('PM10','PM25')) {
 output<-file.path(root,'disease_fits',paste0(cd,'_',definition,'.tsv'))
 if(file.exists(output))next
 C<-environment_design(d$C,env$E,definition);groups<-environment_groups(C)
 groups<-c(list(all_environment=unique(unlist(groups))),groups)
 # Each design adjusts BOTH proteins and phenotype and has its own matched
 # liability calibration. No protein model or phenotype is recycled across C.
 calibration<-fit_age_quadratic_threshold(raw,C,d$age_center,linear)
 factor<-subset(interval_factors(raw,calibration$b),interval=='full')$factor
 shares<-index_shares(calibration$b,C,groups)
 shares[,`:=`(code=cd,definition=definition,n_incident=sum(Y[,1]),N=nrow(C))]
 fwrite(shares,file.path(root,'covariate_shares',paste0(cd,'_',definition,'.tsv')),sep='\t')
 cache<-if(!is.null(s$geometry_cache_directory)&&!any(grepl('^target_',colnames(C))))file.path(s$geometry_cache_directory,paste0('environment_',definition,'.rds'))else NULL
 geom<-if(exists('protein_geometry_or_cache',mode='function'))protein_geometry_or_cache(F,C,a,cache)else geometry(F,C)
 fit<-fit_one(geom,Y,factor,geom$ne)
 variance<-mean((calibration$b[,1]-mean(calibration$b[,1]))^2)
 result<-data.table(code=cd,definition=definition,N=nrow(C),n_incident=sum(Y[,1]),PDV=fit$H,
  CPDV=variance/(1+variance),protein_total_liability_share=fit$H/(1+variance),factor=factor,
  n_covariates=ncol(C),fit_ok=fit$fit$fit_ok,nll=fit$fit$nll,threshold_nll=calibration$nll)
 fwrite(result,paste0(output,'.tmp'),sep='\t');stopifnot(file.rename(paste0(output,'.tmp'),output))
 saveRDS(list(fit=fit$fit,calibration=calibration,columns=colnames(C),bundle_md5=env$source_bundle_md5),file.path(root,'threshold_fits',paste0(cd,'_',definition,'.rds')))
 binary<-which(vapply(seq_len(ncol(C)),function(j)all(C[,j]%in%c(0,1))&&!all(C[,j]==1),logical(1)))
 flags<-list()
 for(j in binary)for(level in 0:1){keep<-C[,j]==level;if(any(keep)&&sum(raw[keep,3])==0)flags[[length(flags)+1L]]<-data.table(term=colnames(C)[j],level=level,N=sum(keep))}
 fwrite(if(length(flags))rbindlist(flags)else data.table(term=character(),level=integer(),N=integer()),file.path(root,'zero_case_categories',paste0(cd,'_',definition,'.tsv')),sep='\t')
 rm(geom,fit,calibration);gc();message('Environment fit complete: ',cd,' ',definition)
}
