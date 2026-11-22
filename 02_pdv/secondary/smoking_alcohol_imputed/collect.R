#!/usr/bin/env Rscript
# Aggregate matched point estimates. These runs do not supply new standard errors.
args<-commandArgs(TRUE);e<-new.env();sys.source(args[1],e);s<-e$settings
suppressPackageStartupMessages(library(data.table))
a<-readRDS(s$analysis_bundle);root<-s$output_directory
expected<-CJ(code=a$codes,design=c('full','smoking','alcohol','smoking_and_alcohol'))
files<-file.path(root,'pdv_fits',paste0(expected$code,'_',expected$design,'.tsv'));stopifnot(all(file.exists(files)))
r<-rbindlist(lapply(files,fread));stopifnot(nrow(r)==500L,all(r$fit_ok),all(is.finite(r$PDV)),!anyDuplicated(r[,.(code,design)]),all(r$N==31082L))
base<-r[design=='full',.(code,primary_PDV=PDV,primary_total_share=protein_total_liability_share)]
r<-merge(r,base,by='code');r[,change_if_omitted:=PDV-primary_PDV]
fwrite(r,file.path(root,'disease_comparison.tsv'),sep='\t')
sets<-list(all_125=a$codes,matched_26=fread(s$matched_diseases)$code)
w<-rbindlist(lapply(sets,function(codes)r[code%in%codes,.(n_diseases=.N,PDV=weighted.mean(PDV,n_incident),protein_total_liability_share=weighted.mean(protein_total_liability_share,n_incident),change_if_omitted=weighted.mean(change_if_omitted,n_incident)),by=design]),idcol='disease_set')
fwrite(w,file.path(root,'weighted_PDV_comparisons.tsv'),sep='\t')
writeLines('500 point fits collected; same imputed cohort in all models; review CPDV stability audit before reporting',file.path(root,'COMPLETE'))
print(w)
