#!/usr/bin/env Rscript
# Manuscript-facing collection orchestrator.
# Analysis-specific collectors remain responsible for disease-level result tables.
# This step refreshes every paper-section primary/secondary summary and full_collect.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript workflow/collection/90_collect_all.R config.R")
e <- new.env(parent = baseenv())
sys.source(normalizePath(args[1]), envir = e)
cfg <- as.list(e)
script <- file.path(cfg$PACKAGE_ROOT, "paper", "91_export_section_collections.R")
if (!file.exists(script)) stop("Missing section collection exporter: ", script)
status <- system2("Rscript", c("--vanilla", shQuote(script), shQuote(normalizePath(args[1]))))
if (!identical(status, 0L)) stop("Section collection exporter failed with exit status ", status)
message("All paper-section collections refreshed.")
