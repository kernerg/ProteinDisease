#!/usr/bin/env Rscript
# Point-only references for collecting the earlier-design localization curves.
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'shared/section_paths.R'))
suppressPackageStartupMessages(library(data.table))
a <- readRDS(pd_result_file('shared/intermediates/analysis_bundle.rds'))
paths <- pd_result_file('02_pdv/primary/disease_fits',paste0(a$codes,'_00.tsv'))
stopifnot(all(file.exists(paths)))
x <- rbindlist(lapply(paths,fread))
fwrite(x,pd_result_file('02_pdv/primary/disease_summary.tsv'),sep='\t')
