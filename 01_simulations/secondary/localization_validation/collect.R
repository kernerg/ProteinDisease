#!/usr/bin/env Rscript
# Collect all600 replicates without rerunning ranking or REML fits.
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'shared/section_paths.R'))
pd_work_directory('01_simulations/secondary/localization_validation')
suppressPackageStartupMessages(library(data.table))
manifest <- fread('replicate_manifest.tsv')
paths <- file.path('results',sprintf('task_%05d.tsv',manifest$task_id))
stopifnot(nrow(manifest)==600L,all(file.exists(paths)))
x <- rbindlist(lapply(paths,fread))
stopifnot(nrow(x)==600L,all(x$status=='ok'),!anyDuplicated(x$task_id))
s <- x[,.(n=.N,mean_estimated_P50=mean(estimated_P50),
 mean_estimated_P50_interpolated=mean(estimated_P50_interpolated),
 mean_oracle_greedy_P50=mean(oracle_greedy_P50),
 fraction_at_or_above_oracle=mean(estimated_P50>=oracle_greedy_P50),
 fraction_interpolated_at_or_above_oracle=mean(estimated_P50_interpolated>=oracle_greedy_P50)),
 by=.(pdv_true,n_causal)]
setorder(s,pdv_true,n_causal)
stopifnot(nrow(s)==6L,all(s$n==100L))
fwrite(s,'validation_summary.tsv',sep='\t')

# Wilson intervals describe Monte Carlo uncertainty in the replicate fraction.
q <- rbind(s[,.(setting=paste0(pdv_true*100,'% PDV; ',n_causal,' causal'),
 method='Grid crossing',fraction=fraction_at_or_above_oracle,n)],
 s[,.(setting=paste0(pdv_true*100,'% PDV; ',n_causal,' causal'),
 method='Interpolated crossing',fraction=fraction_interpolated_at_or_above_oracle,n)])
q[,`:=`(center=(fraction+1.96^2/(2*n))/(1+1.96^2/n),
 half=1.96*sqrt(fraction*(1-fraction)/n+1.96^2/(4*n^2))/(1+1.96^2/n))]
fwrite(q,'SuppFig5_simulation_validation.tsv',sep='\t')
architecture <- rbind(
 s[,.(pdv_true,n_causal,quantity='Causal-protein count',count=n_causal)],
 s[,.(pdv_true,n_causal,quantity='Greedy-oracle P50',count=mean_oracle_greedy_P50)],
 s[,.(pdv_true,n_causal,quantity='Estimated P50',count=mean_estimated_P50_interpolated)])
architecture[,generating_PDV:=paste0('Generating PDV = ',pdv_true*100,'%')]
fwrite(architecture,'SuppFig5c_simulated_architecture.tsv',sep='\t')
message('Collected600 simulations across six settings.')
