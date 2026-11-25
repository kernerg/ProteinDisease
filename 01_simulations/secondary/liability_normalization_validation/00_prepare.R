#!/usr/bin/env Rscript
# Build the independent geometry and seeded500-task design once, then reuse it.
suppressPackageStartupMessages(library(data.table))
a<-commandArgs(TRUE);stopifnot(length(a)==1L)
e<-new.env(parent=baseenv());sys.source(a[1],e);cfg<-as.list(e)
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'01_simulations/shared/simulation_helpers.R'))
root<-cfg$SIMULATION_NORMALIZATION_ROOT;dir.create(root,recursive=TRUE,showWarnings=FALSE)
gfile<-file.path(root,'geometry.rds')
if(!file.exists(gfile))saveRDS(sim_build_geometry_object(30000,1000,25,.3,20261017,'LOCAL_NORMALIZATION_FULL'),gfile,compress=FALSE)
x<-CJ(age_r2=c(.01,.05,.10,.20,.40),replicate=1:100)
x[,task:=.I];x[,seed:=20261017L+as.integer(age_r2*100000)+replicate]
fwrite(x,file.path(root,'tasks.tsv'),sep='\t')
