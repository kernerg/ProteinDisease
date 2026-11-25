#!/usr/bin/env Rscript
# Use the same cohort, disease definitions and liability calibration as primary PDV.
# Only the protein kernel changes: an assay's contribution is weighted by BPR.
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'), 'shared/section_paths.R'))
pd_require_compute()
pd_work_directory('02_pdv/secondary/biological_proportion')
# Require every disease before reporting an incident-case-weighted mean.
library(data.table)
root <- getwd()
codes <- readRDS(pd_result_file('shared/intermediates/analysis_bundle.rds'))$codes
paths <- file.path(root,'fits',paste0(codes,'.tsv'))
missing <- codes[!file.exists(paths)]
if(length(missing)) stop('Missing diseases: ',paste(missing,collapse=', '))
d <- rbindlist(lapply(paths,fread))
stopifnot(nrow(d)==125L,identical(d$code,codes),all(is.finite(d$PDV_BPR)),
          all(is.finite(d$PDV_original)),all(d$n_incident>0),
          uniqueN(d$positive_weights)==1L)
setorder(d,code)
fwrite(d,file.path(root,'disease_estimates.tsv'),sep='\t')
fwrite(d[,.(diseases=.N,original=weighted.mean(PDV_original,n_incident),
            weighted_BPR=weighted.mean(PDV_BPR,n_incident),
            difference=weighted.mean(difference,n_incident),
            pearson_r=cor(PDV_original,PDV_BPR),
            higher=sum(difference>0),lower=sum(difference<0))],
       file.path(root,'summary.tsv'),sep='\t')
