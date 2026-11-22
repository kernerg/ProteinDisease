#!/usr/bin/env Rscript
# Build a complete-case environmental sensitivity cohort, without fitting PDV.
# Preserve raw values separately. Every exclusion and derived variable is audited.
suppressPackageStartupMessages(library(data.table))
args<-commandArgs(TRUE);stopifnot(length(args)==2L)
a<-readRDS(args[1]);root<-args[2]
z<-fread(file.path(root,'baseline_fields.tsv.gz'),data.table=FALSE)
stopifnot(!anyDuplicated(z$eid));z<-z[match(as.character(a$eid),as.character(z$eid)),]
stopifnot(identical(as.character(z$eid),as.character(a$eid)))
value<-function(field)as.numeric(z[[paste0(field,'-0.0')]])
nonnegative<-function(field,less_than_one=FALSE){v<-value(field);if(less_than_one)v[v==-10]<-.5;v[v<0]<-NA_real_;v}
# Townsend can legitimately be negative; do not treat its negative values as missing.
e<-data.frame(eid=as.character(a$eid),townsend=value(189),vigorous_days=nonnegative(904),
 television_hours=nonnegative(1070,TRUE),napping=nonnegative(1190),
 sleeplessness=nonnegative(1200),alcohol_frequency=nonnegative(1558),smoking_status=nonnegative(20116))
# Wheat avoidance is a multiple-response field: code3 denotes wheat products.
# Blank trailing array cells do not imply a missing questionnaire response.
w<-as.matrix(z[,paste0('6144-0.',0:3)])
w<-matrix(suppressWarnings(as.numeric(w)),nrow=nrow(z))
e$wheat_avoidance<-as.integer(rowSums(w==3,na.rm=TRUE)>0)
e$wheat_avoidance[rowSums(w>=1 & w<=5,na.rm=TRUE)==0]<-NA_integer_
# Keep all air-pollution alternatives explicit; no claim of exact paper mapping.
for(field in 24005:24008)e[[paste0('pollution_',field)]]<-nonnegative(field)
# Same eight food components used for diet PC1 in the authors' public code.
diet_ids<-c(1289,1299,1309,1349,1369,1379,1389,1498)
diet<-sapply(diet_ids,nonnegative,less_than_one=TRUE)
colnames(diet)<-paste0('field_',diet_ids)
ok<-complete.cases(diet);stopifnot(sum(ok)>100L)
pc<-prcomp(diet[ok,,drop=FALSE],center=TRUE,scale.=TRUE)
e$diet_PC1<-NA_real_;e$diet_PC1[ok]<-pc$x[,1]
# Cohort choice is exposed for both PM10 and PM2.5. The final fit configuration
# must choose a named field and retain identical participants across designs.
base<-c('townsend','vigorous_days','television_hours','napping','sleeplessness',
        'alcohol_frequency','smoking_status','wheat_avoidance','diet_PC1')
cohorts<-lapply(c('pollution_24005','pollution_24006'),function(pm)which(complete.cases(e[,c(base,pm)])))
names(cohorts)<-c('PM10_2010','PM25_2010')
qc<-data.table(variable=names(e)[-1],N=nrow(e),n_missing=vapply(e[-1],function(x)sum(is.na(x)),integer(1)))
fwrite(qc,file.path(root,'variable_availability.tsv'),sep='\t')
fwrite(data.table(pollution_definition=names(cohorts),N=vapply(cohorts,length,integer(1))),file.path(root,'cohort_availability.tsv'),sep='\t')
saveRDS(list(exposures=e,complete_rows=cohorts,diet_center=pc$center,diet_scale=pc$scale,
 diet_loadings=pc$rotation[,1],diet_field_ids=diet_ids,canonical_eid=as.character(a$eid)),file.path(root,'environment_inputs.rds'))
fwrite(data.table(field_id=diet_ids,loading=pc$rotation[,1]),file.path(root,'diet_PC1_loadings.tsv'),sep='\t')
writeLines('Baseline environmental extraction and missingness audit complete; PDV fits not implied',file.path(root,'PREPARATION_COMPLETE'))
print(qc);print(data.table(pollution_definition=names(cohorts),N=vapply(cohorts,length,integer(1))))
