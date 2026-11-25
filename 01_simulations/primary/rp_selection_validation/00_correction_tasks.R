#!/usr/bin/env Rscript
# Select the original first100 replicates at each of the six primary correlations.
suppressPackageStartupMessages(library(data.table))
a<-commandArgs(TRUE);stopifnot(length(a)==1L)
e<-new.env(parent=baseenv());sys.source(a[1],e);cfg<-as.list(e)
root<-cfg$SIMULATION_RP_SELECTION_ROOT
x<-fread(file.path(root,'binary/replicate_manifest.tsv'))
x<-x[setting=='primary' & replicate<=100L]
setorder(x,generating_rP,replicate)
x[,task:=seq_len(.N)]
stopifnot(nrow(x)==600L,all(x[,.N,by=generating_rP]$N==100L))
fwrite(x,file.path(root,'correction_tasks.tsv'),sep='\t')
