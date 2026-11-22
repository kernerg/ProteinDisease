#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
args<-commandArgs(trailingOnly=TRUE)
config_file<-if(length(args))normalizePath(args[1])else normalizePath("config.R")
e<-new.env(parent=baseenv());sys.source(config_file,envir=e);cfg<-as.list(e)
root<-cfg$PREDICTION_CZ_PRIMARY_ROOT
f<-file.path(root,"model_level","cz_sparse_score_model_level.tsv")
if(!file.exists(f))stop("Missing CZ model-level result: ",f)
X<-fread(f); X[,code:=as.character(code)]; X[,cz_disease:=as.character(cz_disease)]
OK<-X[status=="ok" & is.finite(R2_CZ_obs)]
if ("evaluation_framework" %in% names(OK))
  OK <- OK[evaluation_framework=="bivariate_cumulative_C0_C10"]
if(!nrow(OK))stop("No successful CZ score evaluations")
# Multiple published CZ phenotypes can map to one ICD3. For the manuscript
# comparison choose the published model with the largest observed-scale R2 in
# our exact bivariate C0/C10 evaluation cohort/contrast; alphabetical CZ name is a deterministic tie-break.
setorder(OK,code,-R2_CZ_obs,cz_disease)
BEST<-OK[, .SD[1], by=code]
BEST[,selection_rule:="largest R2_CZ_obs among successfully reconstructed CZ phenotypes mapping to this ICD in the matched bivariate C0/C10 evaluation; alphabetical tie-break"]
dir.create(file.path(root,"summary"),recursive=TRUE,showWarnings=FALSE)
fwrite(BEST,file.path(root,"summary","cz_best_by_icd.tsv"),sep="\t")
fwrite(OK,file.path(root,"summary","cz_all_successful_models.tsv"),sep="\t")
fwrite(data.table(n_successful_models=nrow(OK),n_unique_icd=uniqueN(OK$code),n_best=nrow(BEST)),file.path(root,"summary","cz_summary.tsv"),sep="\t")
message("CZ collection complete: ",nrow(BEST)," ICDs with a selected CZ model")
