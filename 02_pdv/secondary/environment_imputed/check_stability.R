#!/usr/bin/env Rscript
# Re-evaluate selected full-environment threshold fits under the alternate BLAS
# environment. A difference flags CPDV sensitivity, not automatically PDV failure.
args<-commandArgs(TRUE)
here<-dirname(normalizePath(sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])))
source(file.path(here,'helpers.R'));s<-read_environment_settings(args[1])
a<-readRDS(s$analysis_bundle);env<-readRDS(s$environment_design);m<-fread(s$medication_members,data.table=FALSE)
r<-list()
for(cd in c('I51','G20','N40')) {
 d<-expanded_design(a,m,cd);raw<-a$Y[[cd]];C<-environment_design(d$C,env$E,'PM10')
 saved<-readRDS(file.path(s$output_directory,'threshold_fits',paste0(cd,'_PM10.rds')))
 linear<-fit_age_linear_temporal_model(raw[,1],raw[,2],raw[,3],d$C[,'AGE'])
 f<-fit_age_quadratic_threshold(raw,C,d$age_center,linear)
 cp<-function(b){v<-mean((b[,1]-mean(b[,1]))^2);v/(1+v)}
 old<-cp(saved$calibration$b);new<-cp(f$b)
 r[[cd]]<-data.table(code=cd,CPDV_no_override=old,CPDV_override=new,difference=new-old,
  nll_difference=f$nll-saved$calibration$nll,max_probability_difference=max(abs(pnorm(f$b)-pnorm(saved$calibration$b))),stable=abs(new-old)<1e-4)
}
fwrite(rbindlist(r),file.path(s$output_directory,'numerical_stability.tsv'),sep='\t');print(rbindlist(r))
