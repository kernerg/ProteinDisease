#!/usr/bin/env Rscript
# Collect the historical direct-incidence disease-free risk-set predictor as a
# SECONDARY analysis.  Prefer the new secondary location, but fall back to the
# pre-patch Prediction/primary/{fits,model_inputs} tree so existing completed
# results remain usable without a forced rerun.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=1L) stop("Usage: Rscript 05_collect_prediction_univariate_secondary.R config.R")
e <- new.env(parent=baseenv()); sys.source(normalizePath(args[1]),envir=e); cfg <- as.list(e)
preferred <- cfg$PREDICTION_UNIVARIATE_RISKSET_ROOT
legacy <- cfg$PREDICTION_PRIMARY_ROOT
find_summaries <- function(root) {
  d <- file.path(root,"fits")
  if (!dir.exists(d)) return(character())
  list.files(d,pattern="^summary\\.tsv$",recursive=TRUE,full.names=TRUE)
}
ff <- find_summaries(preferred)
source_root <- preferred
if (!length(ff)) {
  ff <- find_summaries(legacy)
  source_root <- legacy
}
if (!length(ff)) stop("No univariate risk-set prediction summaries in either ",preferred," or legacy ",legacy)
out <- rbindlist(lapply(ff,fread),fill=TRUE,use.names=TRUE)
# A legacy-root fallback can coexist with the new nested primary/bivariate tree.
# Explicitly exclude those bivariate summaries so this sensitivity table remains
# the historical direct-incidence risk-set analysis only.
if ("prediction_framework" %in% names(out)) {
  out <- out[is.na(prediction_framework) |
             prediction_framework == "univariate_direct_0to10_baseline_disease_free_riskset"]
}
secondary <- out[mode=="full" & k==0L]
if (!nrow(secondary)) stop("No full k=0 univariate risk-set fits found")
secondary[,analysis_role:="secondary_univariate_riskset"]
secondary[,source_root:=source_root]
setorder(secondary,code)
dir.create(file.path(preferred,"summary"),recursive=TRUE,showWarnings=FALSE)
outfile <- file.path(preferred,"summary","prediction_secondary_univariate_riskset_fullK.tsv")
fwrite(secondary,outfile,sep="\t")
message("Collected ",nrow(secondary)," secondary univariate risk-set prediction fits from ",source_root)
