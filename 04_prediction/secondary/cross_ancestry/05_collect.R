#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table));setDTthreads(1)
stopifnot(nzchar(Sys.getenv('SLURM_JOB_ID')))
out<-commandArgs(TRUE)[1];here<-dirname(normalizePath(sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])));source(file.path(here,'transport_helpers.R'))
stage<-file.path(out,'tables');if(dir.exists(stage))stop('Refusing to overwrite ',stage);dir.create(stage,recursive=TRUE)
t<-fread(file.path(out,'evaluation/disease_point_estimates.tsv'))
boot<-lapply(primary_groups,function(g)readRDS(file.path(out,'resampling',g,'replicates.rds')));names(boot)<-primary_groups
data<-lapply(primary_groups,function(g)readRDS(file.path(out,'evaluation',paste0(g,'.rds'))));names(data)<-primary_groups
stats<-function(x){ok<-is.finite(x);c(SE=if(sum(ok)>1)sd(x[ok])else NA_real_,lower=if(any(ok))unname(quantile(x[ok],.025))else NA_real_,upper=if(any(ok))unname(quantile(x[ok],.975))else NA_real_,n_valid=sum(ok),n_invalid=sum(!ok))}
for(i in seq_len(nrow(t))){
 g<-t$group[i];cd<-t$code[i];m<-t$model[i];j<-match(cd,dimnames(boot[[g]]$observed_R2)[[2]]);k<-match(m,c('BLUP_FE','CZ'))
 x<-boot[[g]]$observed_R2[,j,k];li<-x*boot[[g]]$phenotype_variance_adjustment[,j]*t$nominal_scale[i]
 if(!isTRUE(t$estimable[i])){x[]<-NA_real_;li[]<-NA_real_}
 a<-stats(x);b<-stats(li)
 for(n in names(a))set(t,i,paste0('observed_',n),a[n])
 for(n in names(b))set(t,i,paste0('liability_',n),b[n])
 null<-boot[[g]]$null_observed_R2[,j,k];null<-null[is.finite(null)]
 set(t,i,'null_mean_observed_R2',if(length(null))mean(null)else NA_real_)
 set(t,i,'null_95th_observed_R2',if(length(null))unname(quantile(null,.95))else NA_real_)
 set(t,i,'null_permutation_p',if(length(null)&&is.finite(t$R2_observed[i]))(1+sum(null>=t$R2_observed[i]))/(length(null)+1)else NA_real_)
}
fwrite(t,file.path(stage,'SuppTable_cross_ancestry_disease_results.tsv'),sep='\t')
sets<-list();aggregates<-list();draws<-list();weights<-list();ii<-0L
eligible<-function(g,m='BLUP_FE')t[group==g & model==m & estimable==TRUE & is.finite(R2_observed),code]
common<-Reduce(intersect,lapply(primary_groups,eligible));commonCZ<-Reduce(intersect,lapply(primary_groups,function(g)eligible(g,'CZ')))
add<-function(id,g,ds,m,scheme){
 ii<<-ii+1L
 tt<-t[group==g & model==m];tt<-tt[match(ds,code)]
 d<-data[[g]];b<-boot[[g]];j<-match(ds,colnames(d$Y));k<-match(m,c('BLUP_FE','CZ'))
 w<-if(scheme=='frozen_WB_incident')d$WB_incident_weight[ds]else colSums(d$Y)[ds]
 ro<-if(length(j))matrix(b$observed_R2[,j,k],nrow=b$B)else matrix(numeric(),nrow=b$B,ncol=0)
 adj<-if(length(j))b$phenotype_variance_adjustment[,j,drop=FALSE]else matrix(numeric(),nrow=b$B,ncol=0)
 rw<-if(scheme=='frozen_WB_incident')matrix(rep(w,each=b$B),nrow=b$B)else b$n_cases[,j,drop=FALSE]
 for(scale in c('observed','liability_group','liability_shared_WB_sensitivity')){
  v<-tt$R2_observed;rep<-ro;status<-'ok'
  if(scale=='liability_group'){
   v<-tt$R2_liability;if(length(ds))rep<-sweep(ro*adj,2,tt$nominal_scale,'*')
   if(any(!tt$liability_primary_estimable)){status<-'not_estimable_with_stable_group_specific_calibration';v[]<-NA_real_;rep[]<-NA_real_}
  }
  if(scale=='liability_shared_WB_sensitivity'){
   v<-tt$R2_liability_shared_WB_sensitivity;if(length(ds))rep<-sweep(ro,2,tt$shared_WB_calibration_multiplier,'*')
   status<-'sensitivity_only_WB_calibration_held_fixed_across_groups'
  }
  rr<-vapply(seq_len(b$B),function(h)weighted_mean_strict(rep[h,],rw[h,]),numeric(1));a<-stats(rr)
  point<-weighted_mean_strict(v,w);if(!length(ds))status<-'no_common_estimable_diseases'
  nul<-NA_real_;nullmean<-nullupper<-pnull<-NA_real_
  if(scale=='observed'&&b$P>0&&length(ds)){
   nr<-matrix(b$null_observed_R2[,j,k],nrow=dim(b$null_observed_R2)[1])
   nul<-apply(nr,1,function(x)weighted_mean_strict(x,w));nullmean<-mean(nul,na.rm=TRUE);nullupper<-unname(quantile(nul,.95,na.rm=TRUE));pnull<-(1+sum(nul>=point,na.rm=TRUE))/(1+sum(is.finite(nul)))
  }
  key<-paste(id,g,m,scale,sep='|')
  aggregates[[key]]<<-data.table(comparison_id=id,group=g,model=m,scale=scale,weight_scheme=scheme,n_diseases=length(ds),eligible_N=nrow(d$Y),sum_disease_incident_events=if(length(ds))sum(colSums(d$Y)[ds])else 0,estimate=point,SE=a['SE'],lower=a['lower'],upper=a['upper'],n_valid=a['n_valid'],n_invalid=a['n_invalid'],status=status,null_mean=nullmean,null_95th=nullupper,null_permutation_p=pnull,disease_set=paste(ds,collapse=';'))
  draws[[key]]<<-rr
 }
 if(length(ds))weights[[ii]]<<-data.table(comparison_id=id,group=g,model=m,code=ds,weight_scheme=scheme,point_weight=as.numeric(w),normalized_weight=as.numeric(w/sum(w)),frozen_WB_incident_count=as.numeric(d$WB_incident_weight[ds]))
}
for(g in primary_groups){
 add('within_group_125_available',g,eligible(g),'BLUP_FE','group_incident')
 add('common_all_four_populations',g,common,'BLUP_FE','frozen_WB_incident')
 ds<-intersect(eligible(g),eligible(g,'CZ'))
 for(m in c('BLUP_FE','CZ')){
  add('matched_CZ_within_group',g,ds,m,'group_incident')
  add('matched_CZ_frozen_WB_weights',g,ds,m,'frozen_WB_incident')
  add('matched_CZ_common_all_four_populations',g,commonCZ,m,'frozen_WB_incident')
 }
}
for(g in setdiff(primary_groups,'White_British_22006')){
 ds<-intersect(eligible('White_British_22006'),eligible(g))
 for(gg in c('White_British_22006',g))add(paste0('WB_matched_to_',g),gg,ds,'BLUP_FE','frozen_WB_incident')
}
A<-rbindlist(aggregates);fwrite(A,file.path(stage,'SuppTable_cross_ancestry_aggregate_results.tsv'),sep='\t');fwrite(rbindlist(weights),file.path(stage,'SuppTable_cross_ancestry_disease_sets_weights.tsv'),sep='\t')
paired<-list();retention<-list()
for(g in primary_groups)for(id in c('matched_CZ_within_group','matched_CZ_frozen_WB_weights','matched_CZ_common_all_four_populations'))for(sc in unique(A$scale)){
 x<-A[comparison_id==id & group==g & model=='BLUP_FE' & scale==sc];y<-A[comparison_id==id & group==g & model=='CZ' & scale==sc]
 bx<-draws[[paste(id,g,'BLUP_FE',sc,sep='|')]];by<-draws[[paste(id,g,'CZ',sc,sep='|')]];a<-stats(bx-by)
 paired[[paste(id,g,sc)]]<-data.table(comparison_id=id,group=g,scale=sc,n_diseases=x$n_diseases,BLUP_FE_minus_CZ=x$estimate-y$estimate,SE=a['SE'],lower=a['lower'],upper=a['upper'],n_invalid=a['n_invalid'])
}
for(g in setdiff(primary_groups,'White_British_22006'))for(sc in unique(A$scale)){
 id<-paste0('WB_matched_to_',g);x<-A[comparison_id==id & group==g & scale==sc];y<-A[comparison_id==id & group=='White_British_22006' & scale==sc]
 bx<-draws[[paste(id,g,'BLUP_FE',sc,sep='|')]];by<-draws[[paste(id,'White_British_22006','BLUP_FE',sc,sep='|')]]
 rr<-bx/by;rr[!is.finite(rr)]<-NA_real_;a<-stats(rr)
 retention[[paste(g,sc)]]<-data.table(group=g,scale=sc,n_diseases=x$n_diseases,retention_ratio_of_matched_weighted_means=x$estimate/y$estimate,SE=a['SE'],lower=a['lower'],upper=a['upper'],n_invalid=a['n_invalid'],definition='ratio of matched frozen-WB-case-weighted mean R2; independently resampled populations; no PDV denominator')
}
fwrite(rbindlist(paired),file.path(stage,'SuppTable_cross_ancestry_paired_model_differences.tsv'),sep='\t');fwrite(rbindlist(retention),file.path(stage,'SuppTable_cross_ancestry_retention.tsv'),sep='\t')
pd<-list()
for(g in primary_groups){
 b<-boot[[g]];d<-data[[g]];ds<-intersect(eligible(g),eligible(g,'CZ'))
 for(cd in ds){j<-match(cd,colnames(d$Y));x<-t[group==g & model=='BLUP_FE' & code==cd];y<-t[group==g & model=='CZ' & code==cd]
  diff<-b$observed_R2[,j,1]-b$observed_R2[,j,2];a<-stats(diff);l<-stats(diff*b$phenotype_variance_adjustment[,j]*x$nominal_scale)
  pd[[paste(g,cd)]]<-data.table(group=g,code=cd,observed_difference=x$R2_observed-y$R2_observed,observed_SE=a['SE'],observed_lower=a['lower'],observed_upper=a['upper'],liability_difference=x$R2_liability-y$R2_liability,liability_SE=l['SE'],liability_lower=l['lower'],liability_upper=l['upper'],calibration_status=x$calibration_status)
 }
}
fwrite(rbindlist(pd),file.path(stage,'SuppTable_cross_ancestry_disease_paired_differences.tsv'),sep='\t')
sampling<-list()
for(g in primary_groups){
 d<-data[[g]];b<-boot[[g]];ri<-which(d$nonprioritized)
 if(!length(ri)||is.null(b$nonprioritized_observed_R2))next
 sb<-compute_all_metrics(d$Y[ri,,drop=FALSE],d$BLUP_FE[ri,,drop=FALSE],subset_design(d$C,ri))
 sc<-compute_all_metrics(d$Y[ri,,drop=FALSE],d$CZ[ri,,drop=FALSE],subset_design(d$C,ri))
 valid<-colnames(d$Y)[sb$n_cases>=20 & sb$n_controls>=20 & length(ri)>=100]
 for(m in c('BLUP_FE','CZ')){
  ds<-intersect(valid,eligible(g,m));j<-match(ds,colnames(d$Y));k<-match(m,c('BLUP_FE','CZ'));w<-d$WB_incident_weight[ds]
  full<-t[group==g & model==m];full<-full[match(ds,code)]
  sm<-if(m=='BLUP_FE')sb else sc
  rp<-vapply(seq_len(b$B),function(h)weighted_mean_strict(b$nonprioritized_observed_R2[h,j,k],w),numeric(1))
  fp<-vapply(seq_len(b$B),function(h)weighted_mean_strict(b$observed_R2[h,j,k],w),numeric(1))
  aa<-stats(rp);dd<-stats(rp-fp)
  sampling[[paste(g,m)]]<-data.table(group=g,model=m,scale='observed',full_N=nrow(d$Y),nonprioritized_N=length(ri),n_diseases=length(ds),full_R2_matched=weighted_mean_strict(full$R2_observed,w),nonprioritized_R2=weighted_mean_strict(sm$r2[ds],w),nonprioritized_SE=aa['SE'],nonprioritized_lower=aa['lower'],nonprioritized_upper=aa['upper'],nonprioritized_minus_full=weighted_mean_strict(sm$r2[ds],w)-weighted_mean_strict(full$R2_observed,w),difference_SE=dd['SE'],difference_lower=dd['lower'],difference_upper=dd['upper'],n_invalid=dd['n_invalid'],disease_set=paste(ds,collapse=';'),definition='Exclude field-30903=1; retain frozen predictors; match diseases and original frozen WB case weights across full and subset; refit covariate adjustment; filter the same participant bootstrap draws; sensitivity only')
 }
}
fwrite(rbindlist(sampling),file.path(stage,'SuppTable_cross_ancestry_sampling_sensitivity.tsv'),sep='\t')
saveRDS(draws,file.path(stage,'aggregate_bootstrap_replicates.rds'),compress=FALSE)
writeLines(as.character(Sys.time()),file.path(stage,'COMPLETE'))
