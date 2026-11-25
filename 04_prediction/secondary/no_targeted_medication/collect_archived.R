#!/usr/bin/env Rscript
# Collect the matched clinical comparison; preserve the original shared bootstrap seed.
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'shared/section_paths.R'))
pd_require_compute()
suppressPackageStartupMessages(library(data.table))
a <- readRDS(pd_result_file('shared/intermediates/analysis_bundle.rds'))
ready <- fread(pd_source_file('intermediate/reference/carrasco_zanini_2024/cz_model_readiness.tsv'))
codes <- sort(unique(ready[analysis_status=='READY' & !is.na(code), code]))
root <- pd_result_file('03_baseline_augmented_prediction')
stopifnot(length(codes)==26L)
for (name in c('point_estimates.tsv','bootstrap_replicates.tsv.gz')) {
  paths <- file.path(root,'fits',codes,name)
  stopifnot(all(file.exists(paths)))
  x <- rbindlist(lapply(paths,fread))
  x <- x[method %in% c('baseline','baseline_HYBRID','baseline_sparse')]
  fwrite(x,file.path(root,name),sep='\t')
}
message('Collected all26 earlier-design comparisons; total liability; 1000 shared bootstrap draws.')
