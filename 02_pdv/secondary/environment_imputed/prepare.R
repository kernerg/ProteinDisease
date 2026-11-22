#!/usr/bin/env Rscript
# Prepare the ten environmental concepts on the SAME 31,082 participants.
# Smoking/alcohol-status imputation is inherited from the approved imputed
# bundle. New imputation uses baseline exposures only, never disease outcomes.
suppressPackageStartupMessages(library(data.table))
args<-commandArgs(TRUE);stopifnot(length(args)==3L)
a<-readRDS(args[1]);z<-fread(args[2],data.table=FALSE);root<-args[3]
dir.create(root,recursive=TRUE,showWarnings=FALSE)
stopifnot(length(a$eid)==31082L,!anyDuplicated(z$eid))
z<-z[match(as.character(a$eid),as.character(z$eid)),]
stopifnot(identical(as.character(z$eid),as.character(a$eid)))
# 1. Decode negative UKB response codes explicitly. Townsend may legitimately
# be negative. Code -10 means less than one for quantitative diet/TV fields.
value<-function(id)as.numeric(z[[paste0(id,'-0.0')]])
nonnegative<-function(id,less_one=FALSE){v<-value(id);if(less_one)v[v==-10]<-.5;v[v<0]<-NA_real_;v}
raw<-list(townsend=value(189),vigorous_days=nonnegative(904),television_hours=nonnegative(1070,TRUE),
 napping=nonnegative(1190),sleeplessness=nonnegative(1200),alcohol_frequency=nonnegative(1558),
 PM10_2010=nonnegative(24005),PM25_2010=nonnegative(24006))
stopifnot(all(na.omit(raw$vigorous_days)%in%0:7),all(na.omit(raw$napping)%in%1:3),
 all(na.omit(raw$sleeplessness)%in%1:3),all(na.omit(raw$alcohol_frequency)%in%1:6))
w<-as.matrix(z[,paste0('6144-0.',0:3)])
w<-matrix(suppressWarnings(as.numeric(w)),nrow=nrow(z))
raw$wheat_avoidance<-as.numeric(rowSums(w==3,na.rm=TRUE)>0)
raw$wheat_avoidance[rowSums(w>=1 & w<=5,na.rm=TRUE)==0]<-NA_real_
# 2. Freeze one outcome-independent imputation value for each variable.
# Ordinal napping/insomnia and alcohol-frequency responses retain valid codes.
audit<-list();imputed<-list();masks<-list()
impute<-function(v,name,method='median') {
 observed<-v[is.finite(v)];stopifnot(length(observed)>100L)
 replacement<-if(method=='mode'){u<-sort(unique(observed));u[which.max(tabulate(match(observed,u),nbins=length(u)))]}else median(observed)
 missing<-!is.finite(v);original<-v;v[missing]<-replacement
 stopifnot(all(is.finite(v)),identical(v[!missing],original[!missing]))
 audit[[name]]<<-data.table(variable=name,N=length(v),n_imputed=sum(missing),method=method,value=replacement)
 masks[[name]]<<-missing;v
}
for(name in names(raw))imputed[[name]]<-impute(raw[[name]],name,if(name%in%c('napping','sleeplessness','alcohol_frequency','wheat_avoidance'))'mode'else'median')
# 3. Learn diet PC1 on complete observations, as in the public author code.
# Impute missing FOOD COMPONENTS, then project using the same frozen loadings.
diet_ids<-c(1289,1299,1309,1349,1369,1379,1389,1498)
diet<-sapply(diet_ids,nonnegative,less_one=TRUE);colnames(diet)<-paste0('field_',diet_ids)
complete<-complete.cases(diet);stopifnot(sum(complete)>100L)
pc<-prcomp(diet[complete,,drop=FALSE],center=TRUE,scale.=TRUE)
filled<-diet
for(j in seq_len(ncol(diet)))filled[,j]<-impute(diet[,j],paste0('diet_',diet_ids[j]),'median')
diet_score<-drop(sweep(sweep(filled,2,pc$center,'-'),2,pc$scale,'/')%*%pc$rotation[,1])
stopifnot(max(abs(diet_score[complete]-pc$x[,1]))<1e-8)
# 4. Air pollution follows the authors' rank-inverse-normal convention.
# PM10 is an explicit operational definition; PM2.5 is a parallel sensitivity.
# Both are 2010 residential estimates, not contemporaneous measurements at
# every participant's blood draw. No exact author-field mapping is asserted.
irnt<-function(v)qnorm((rank(v,ties.method='average')-.5)/length(v))
E<-cbind(ENV_townsend=imputed$townsend,ENV_vigorous_days=imputed$vigorous_days,
 ENV_television_hours=imputed$television_hours,ENV_napping=imputed$napping,
 ENV_sleeplessness=imputed$sleeplessness,ENV_wheat_avoidance=imputed$wheat_avoidance,
 ENV_diet_PC1=diet_score,ENV_alcohol_frequency=7-imputed$alcohol_frequency,
 ENV_PM10_2010=irnt(imputed$PM10_2010),ENV_PM25_2010=irnt(imputed$PM25_2010))
stopifnot(nrow(E)==31082L,all(is.finite(E)),all(apply(E,2,sd)>0))
saveRDS(list(E=E,eid=as.character(a$eid),imputation_masks=masks,diet_loadings=pc$rotation[,1],diet_center=pc$center,
 diet_scale=pc$scale,diet_field_ids=diet_ids,source_bundle_md5=unname(tools::md5sum(args[1])),
 source_fields_md5=unname(tools::md5sum(args[2]))),file.path(root,'environment_design.rds'))
fwrite(rbindlist(audit),file.path(root,'imputation_audit.tsv'),sep='\t')
fwrite(data.table(field_id=diet_ids,loading=pc$rotation[,1]),file.path(root,'diet_loadings.tsv'),sep='\t')
writeLines('All 31082 retained; finite environmental design; observed responses preserved; diet projection validated',file.path(root,'PREPARATION_COMPLETE'))
print(rbindlist(audit))
