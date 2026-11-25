source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'shared/section_paths.R'))
pd_require_compute()
pd_work_directory('02_pdv/secondary/survivor_restriction')
suppressPackageStartupMessages(library(data.table))
a <- readRDS('analysis_inputs.rds')$inputs
f <- list.files('fits',pattern='\\.tsv$',full.names=TRUE)
x <- rbindlist(lapply(f,fread));stopifnot(nrow(x)==250L,all(x$fit_ok),all(is.finite(x$PDV)))
y <- merge(x[cohort=='10y_survivors'],x[cohort=='5y_survivors'],by='code',suffixes=c('_A','_B'))
stopifnot(nrow(y)==125L,setequal(y$code,a$codes))
y[,delta_PDV:=PDV_B-PDV_A]
fwrite(y,'disease_comparison.tsv',sep='\t')
# Primary aggregate uses identical weights from the original cohort in both
# means; B-weighted results are a separately labeled sensitivity analysis.
r <- rbindlist(lapply(c('A','B'),function(k){w<-y[[paste0('n_incident_',k)]];pa<-weighted.mean(y$PDV_A,w);pb<-weighted.mean(y$PDV_B,w);data.table(weights=paste0('cohort_',k,'_incident_counts'),PDV_A=pa,PDV_B=pb,delta=pb-pa)}))
fwrite(r,'weighted_comparison.tsv',sep='\t')
writeLines('Point estimates only; paired participant-resampling uncertainty has not been computed.','COMPLETE_POINTS')
