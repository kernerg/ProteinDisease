#!/usr/bin/env Rscript
# Historical compatibility alias only.
# Canonical: paper/05_temporal/primary/03_collect_trivariate_unbounded_lowrank_reml_temporal.R
args <- commandArgs(trailingOnly=TRUE)
this_file <- sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
root <- dirname(dirname(dirname(dirname(normalizePath(this_file)))))
script <- file.path(root,'paper','05_temporal','primary','03_collect_trivariate_unbounded_lowrank_reml_temporal.R')
status <- system2(file.path(R.home('bin'),'Rscript'),c('--vanilla',script,args))
quit(status=status)
