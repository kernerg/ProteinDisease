source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'shared/section_paths.R'))
pd_require_compute()
pd_work_directory('02_pdv/secondary/survivor_restriction')
# Paired delete-group uncertainty includes recalibration and refitting.
suppressPackageStartupMessages(library(data.table))
point <- fread('disease_comparison.tsv')
x <- rbindlist(lapply(list.files('jackknife_fits',pattern='[.]tsv$',full.names=TRUE),fread))
stopifnot(nrow(x)==125L*50L*2L,all(x$fit_ok),all(is.finite(x$PDV)),!anyDuplicated(x[,.(code,cohort,replicate)]))
A <- x[cohort=='10y_survivors'];B <- x[cohort=='5y_survivors']
y <- merge(A,B,by=c('code','replicate'),suffixes=c('_A','_B'))
stopifnot(nrow(y)==125L*50L,all(y$N_A<y$N_B))
y[,delta_PDV:=PDV_B-PDV_A]
jkse <- function(v){stopifnot(length(v)==50L);sqrt(49/50*sum((v-mean(v))^2))}
s <- y[,.(se_A=jkse(PDV_A),se_B=jkse(PDV_B),se_delta=jkse(delta_PDV),cov_AB=49/50*sum((PDV_A-mean(PDV_A))*(PDV_B-mean(PDV_B)))),by=code]
s <- merge(point,s,by='code');s[,p_delta:=2*pnorm(-abs(delta_PDV/se_delta))];s[,p_delta_BH:=p.adjust(p_delta,'BH')]
fwrite(s,'disease_comparison_jackknife.tsv',sep='\t')
# Both estimates always use identical disease weights within each deletion.
weighted <- rbindlist(lapply(c('A','B'),function(k){
 tmp <- copy(y)
 tmp[,comparison_weight:=tmp[[paste0('n_incident_',k)]]]
 r <- tmp[,.(PDV_A=weighted.mean(PDV_A,comparison_weight),PDV_B=weighted.mean(PDV_B,comparison_weight)),by=replicate]
 r[,`:=`(delta=PDV_B-PDV_A,weights=paste0('cohort_',k,'_incident_counts'))];r
}))
fwrite(weighted,'weighted_jackknife_deletions.tsv',sep='\t')
summary <- merge(fread('weighted_comparison.tsv'),weighted[,.(se_A=jkse(PDV_A),se_B=jkse(PDV_B),se_delta=jkse(delta),cov_AB=49/50*sum((PDV_A-mean(PDV_A))*(PDV_B-mean(PDV_B)))),by=weights],by='weights')
summary[,`:=`(p_delta=2*pnorm(-abs(delta/se_delta)),CI95_low=delta-qnorm(.975)*se_delta,CI95_high=delta+qnorm(.975)*se_delta)]
fwrite(summary,'weighted_comparison_jackknife.tsv',sep='\t')
writeLines('PASS: all125 diseases and50 paired deletions; recalibrated/refitted in both cohorts; weights recomputed within deletion.','COMPLETE_JACKKNIFE')
print(summary)
