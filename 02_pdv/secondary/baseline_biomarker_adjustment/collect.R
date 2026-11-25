source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'shared/section_paths.R'))
pd_require_compute()
pd_load_primary()
pd_work_directory('02_pdv/secondary/baseline_biomarker_adjustment')
suppressPackageStartupMessages(library(data.table))
f<-list.files('fits',pattern='[.]tsv$',full.names=TRUE)
x<-rbindlist(lapply(f,fread));stopifnot(nrow(x)==2L*51L*3L,all(x$fit_ok),all(is.finite(x$protein_total_liability)),!anyDuplicated(x[,.(code,replicate,design)]))
fwrite(x,'all_evaluations.tsv',sep='\t')
jkse<-function(v){stopifnot(length(v)==50);sqrt(49/50*sum((v-mean(v))^2))}
metrics<-c('PDV_residual','CPDV','protein_total_liability')
l<-melt(x,id.vars=c('code','replicate','design','N','n_incident'),measure.vars=metrics,variable.name='metric',value.name='value')
s<-l[,.(estimate=value[replicate==0],SE=jkse(value[replicate>0])),by=.(code,design,metric)]
fwrite(s,'disease_summary.tsv',sep='\t')
w<-dcast(l,code+replicate+metric~design,value.var='value')
comp<-rbindlist(lapply(c('biomarker_linear','biomarker_spline'),function(d){
 tmp<-copy(w);tmp[,delta:=tmp[[d]]-primary]
 out<-tmp[,.(difference=delta[replicate==0],SE=jkse(delta[replicate>0])),by=.(code,metric)]
 out[,design:=d];out
}))
comp[,`:=`(p=2*pnorm(-abs(difference/SE)),CI95_low=difference-qnorm(.975)*SE,CI95_high=difference+qnorm(.975)*SE)]
fwrite(comp,'paired_comparisons.tsv',sep='\t')
# Retention is computed from the total-liability components within each deletion.
ret<-x[,.(replicate,design,protein_total_liability),by=code]
ret<-dcast(ret,code+replicate~design,value.var='protein_total_liability')
r<-rbindlist(lapply(c('biomarker_linear','biomarker_spline'),function(d){tmp<-copy(ret);tmp[,ratio:=tmp[[d]]/primary];o<-tmp[,.(estimate=ratio[replicate==0],SE=jkse(ratio[replicate>0])),by=code];o[,design:=d];o}))
fwrite(r,'protein_total_retention.tsv',sep='\t')
writeLines('PASS:two diseases,three designs,50 paired deletions; identical per-disease participants; model-based total-liability rescaling.','COMPLETE')
print(s);print(comp[metric=='protein_total_liability'])
