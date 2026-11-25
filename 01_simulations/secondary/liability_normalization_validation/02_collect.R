#!/usr/bin/env Rscript
# Collect all500 independent normalization-validation fits without refitting.
suppressPackageStartupMessages(library(data.table))
a<-commandArgs(TRUE);stopifnot(length(a)==1L)
e<-new.env(parent=baseenv());sys.source(a[1],e);cfg<-as.list(e)
root<-cfg$SIMULATION_NORMALIZATION_ROOT
files<-file.path(root,'fits',sprintf('%03d.tsv',1:500))
if(!all(file.exists(files)))stop('Normalization fits missing; retain completed fits and finish missing tasks.')
x<-rbindlist(lapply(files,fread))
stopifnot(nrow(x)==500L,all(x$fit_ok),!anyDuplicated(x[,.(age_r2,replicate)]),
          all(x[, .N,by=age_r2]$N==100L))
# The final manuscript convention retains fitted marginal incidence, sensitivity
# and ascertainment. Only the residual observed-variance normalization changes.
stopifnot(max(abs(x$new-x$old*(x$Vp+x$Ve)/x$binary_variance))<1e-10)
fwrite(x,file.path(root,'replicates.tsv'),sep='\t')
