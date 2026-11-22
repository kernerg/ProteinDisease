#!/usr/bin/env Rscript
# Collect PRIMARY prediction results: bivariate C0/C10 full-proteome k=0 only.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=1L) stop("Usage: Rscript 03_collect_prediction.R config.R")
e <- new.env(parent=baseenv()); sys.source(normalizePath(args[1]),envir=e); cfg <- as.list(e)
root <- cfg$PREDICTION_BIVARIATE_PRIMARY_ROOT
ff <- list.files(file.path(root,"fits"),pattern="^summary\\.tsv$",recursive=TRUE,full.names=TRUE)
if (!length(ff)) stop("No primary bivariate prediction summary files found under ",root)
out <- rbindlist(lapply(ff,fread),fill=TRUE,use.names=TRUE)
primary <- out[k==0L & mode=="full" & prediction_framework=="bivariate_cumulative_C0_C10"]
if (!nrow(primary)) stop("No primary bivariate full k=0 prediction fits found under ",root)
if ("status" %in% names(primary)) primary <- primary[status=="ok"]
setorder(primary,code)
dir.create(file.path(root,"summary"),recursive=TRUE,showWarnings=FALSE)
outfile <- file.path(root,"summary","prediction_primary_bivariate_fullK.tsv")
fwrite(primary,outfile,sep="\t")
message("Collected ",nrow(primary)," PRIMARY bivariate full-K prediction fits: ",outfile)
