#!/usr/bin/env Rscript
# Rebuild clinical prediction tables from saved jackknife evaluations.
# This lightweight collection stage does not need participant-level data.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript collect.R /path/to/results")
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_path)), "summarize.R"))
results <- normalizePath(args[1], mustWork = TRUE)
directory <- file.path(results, "04_prediction/primary/clinical_comparison")
input <- file.path(directory, "jackknife_replicates.tsv")
if (!file.exists(input)) stop("Run clinical uncertainty evaluation first: ", input)
summary <- summarize_clinical_predictions(fread(input), directory)
print(summary)
