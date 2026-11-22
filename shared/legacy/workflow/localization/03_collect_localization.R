#!/usr/bin/env Rscript
# Collect P25/P50/P75/P90 and localization calibration across diseases.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args) < 1L)
  stop("Usage: Rscript localization/03_collect_localization.R ROOT [output.tsv]")
root <- normalizePath(args[1],mustWork=TRUE)
outfile <- if (length(args)>=2L) args[2] else file.path(root,"localization_all_diseases.tsv")
ff <- list.files(root,pattern="^localization_summary\\.tsv$",recursive=TRUE,full.names=TRUE)
if (!length(ff)) stop("No localization_summary.tsv files below ",root)

ans <- rbindlist(lapply(ff,function(f) {
  z <- fread(f)
  z[,source_file:=f]
  z
}),fill=TRUE)
if ("code" %in% names(ans)) setorder(ans,code)
fwrite(ans,outfile,sep="\t")
message("Wrote ",nrow(ans)," disease summaries to ",outfile)
