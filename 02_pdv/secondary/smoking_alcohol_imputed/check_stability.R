#!/usr/bin/env Rscript
# Compare imputed full-model fits across the two numerical environments that
# previously exposed unstable missing-category coefficients. No PDV is refitted.
args<-commandArgs(TRUE);e<-new.env();sys.source(args[1],e);s<-e$settings
source(s$shared_helpers);load_backend(s)
a<-readRDS(s$analysis_bundle);m<-fread(s$medication_members,data.table=FALSE);rows<-list()
for(cd in c('I51','G20','N40')) {
 d<-expanded_design(a,m,cd);raw<-a$Y[[cd]];C<-d$C
 stored<-readRDS(file.path(s$output_directory,'threshold_fits',paste0(cd,'.rds')))
 f<-fit_age_quadratic_threshold(raw,C,d$age_center,stored$linear)
 share<-function(b){v<-mean((b[,1]-mean(b[,1]))^2);v/(1+v)}
 old<-share(stored$full$b);new<-share(f$b)
 rows[[cd]]<-data.table(code=cd,CPDV_no_override=old,CPDV_override=new,difference=new-old,
  nll_difference=f$nll-stored$full$nll,max_probability_difference=max(abs(pnorm(f$b)-pnorm(stored$full$b))),
  numerically_stable=abs(new-old)<1e-4)
}
r<-rbindlist(rows);fwrite(r,file.path(s$output_directory,'numerical_stability.tsv'),sep='\t');print(r)
