#!/usr/bin/env Rscript
# Use the same cohort, disease definitions and liability calibration as primary PDV.
# Only the protein kernel changes: an assay's contribution is weighted by BPR.
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'), 'shared/section_paths.R'))
pd_require_compute()
pd_work_directory('02_pdv/secondary/biological_proportion')

suppressPackageStartupMessages(library(data.table))
# The unpublished BPR table is supplied privately through SourceData, never GitHub.
input_file <- pd_source_file('reference/BPR/biological_proportion_estimates.csv')
bpr <- fread(input_file)
required <- c('Assay', 'bioprop_estimate')
stopifnot(all(required %in% names(bpr)), !anyDuplicated(bpr$Assay))

# Clip estimates to the agreed 0–1 range. Missing estimates have zero weight.
raw_weight <- bpr$bioprop_estimate
weight <- pmin(1, pmax(0, raw_weight))
weight[!is.finite(weight)] <- 0
weights <- data.table(assay=bpr$Assay, weight=weight)
fwrite(weights, 'weights.tsv', sep='\t')
message('Prepared ', nrow(weights), ' assay weights; absent assays receive zero during fitting.')
