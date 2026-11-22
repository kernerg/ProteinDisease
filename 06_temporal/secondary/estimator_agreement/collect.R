#!/usr/bin/env Rscript
# Collect the 125 checked full-interval trivariate point fits.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
root <- normalizePath(args[1])
codes <- readLines(file.path(root, "fold_jobs/codes.txt"))
directory <- file.path(root, "06_temporal/secondary/estimator_agreement")
fits <- rbindlist(lapply(codes, function(code) fread(file.path(directory, "fits", paste0(code, ".tsv")))))
stopifnot(nrow(fits) == 125L, !anyDuplicated(fits$code), all(fits$fit_ok),
          all(fits$reference_max_error < 1e-4))
fwrite(fits, file.path(directory, "trivariate_full_interval.tsv"), sep = "\t")
bivariate <- fread(file.path(root, "02_pdv/primary/disease_summary.tsv"))[, .(code, pdv_bivariate = PDV)]
matched <- merge(bivariate, fits[, .(code, pdv_trivariate = full_interval_PDV)], by = "code")
stopifnot(nrow(matched) == 125L)
fwrite(matched, file.path(directory, "comparison.tsv"), sep = "\t")
writeLines("125 point fits reproduce saved interval PDVs within 1e-4; no correlation or jackknife rerun.",
           file.path(directory, "VALIDATED"))
