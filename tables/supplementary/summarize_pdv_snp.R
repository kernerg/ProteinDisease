#!/usr/bin/env Rscript
# Unweighted across-disease correlation; retain the unbounded point estimates.
# This is a numerical collector, not a new model fit.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
root <- normalizePath(args[1])
d <- fread(file.path(root, '05_cross_modality/primary/protein_snp_comparison/Fig5a_expanded_values.tsv'))
stopifnot(nrow(d) == 125L, !anyDuplicated(d$code), all(is.finite(d$PDV)), all(is.finite(d$incident)))
test <- cor.test(d$PDV, d$incident, method = 'pearson')
summary <- data.table(n_diseases = nrow(d), Pearson_r = unname(test$estimate), p = test$p.value,
                     weighting = 'Unweighted across diseases', scale = 'Residual liability')
fwrite(summary, file.path(dirname(file.path(root, '05_cross_modality/primary/protein_snp_comparison/Fig5a_expanded_values.tsv')),
                          'across_disease_correlation.tsv'), sep = '\t')
print(summary)
