#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table));a<-commandArgs(TRUE);if(length(a)!=1)stop('Usage: Rscript ... config.R');e<-new.env(parent=baseenv());sys.source(normalizePath(a[1]),envir=e);cfg<-as.list(e);source(file.path(cfg$ANNEX_DIR,'R','annex_helpers.R'))
var<-fread(file.path(cfg$INPUT_BUILD_ROOT,'02_natural_ppcs','PPC_variance_explained.tsv'))
rows<-rbindlist(lapply(1:10,function(j){pp<-paste0('PPC',j);f<-file.path(cfg$ANNEX_PPC_H2_ROOT,pp,paste0(pp,'.hsq'));data.table(PPC=pp,PPC_number=j,h2=read_hsq_key(f,'V(G)/Vp'),h2_se=read_hsq_key(f,'V(G)/Vp',3L),hsq_file=f)}),fill=TRUE)
# Accept either the explicit variance_fraction name or the second numeric column.
if('variance_fraction'%in%names(var)) rows[,proteome_variance_fraction:=var$variance_fraction[match(PPC_number,seq_len(nrow(var)))]] else {num<-setdiff(names(var)[vapply(var,is.numeric,logical(1))],c('PPC_number')); if(length(num))rows[,proteome_variance_fraction:=var[[num[1]]][PPC_number]]}
fwrite(rows,file.path(cfg$ANNEX_PPC_H2_ROOT,'PPC1_PPC10_snp_h2.tsv'),sep='\t')
