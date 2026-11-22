#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
args<-commandArgs(trailingOnly=TRUE);config_file<-if(length(args))normalizePath(args[1])else normalizePath("config.R")
e<-new.env(parent=baseenv());sys.source(config_file,envir=e);cfg<-as.list(e)
root<-cfg$PREDICTION_CZ_UNIVARIATE_RISKSET_ROOT
f<-file.path(root,"model_level","cz_sparse_score_model_level_univariate_riskset.tsv")
if(!file.exists(f))stop("Missing secondary univariate CZ result: ",f)
X<-fread(f);X[,code:=as.character(code)];X[,cz_disease:=as.character(cz_disease)]
OK<-X[status=="ok" & is.finite(R2_CZ_obs)];if(!nrow(OK))stop("No successful secondary CZ evaluations")
setorder(OK,code,-R2_CZ_obs,cz_disease);BEST<-OK[, .SD[1],by=code]
BEST[,selection_rule:="largest R2_CZ_obs among reconstructed CZ phenotypes in the secondary direct-risk-set evaluation; alphabetical tie-break"]
dir.create(file.path(root,"summary"),recursive=TRUE,showWarnings=FALSE)
fwrite(BEST,file.path(root,"summary","cz_best_by_icd_univariate_riskset.tsv"),sep="\t")
fwrite(OK,file.path(root,"summary","cz_all_successful_models_univariate_riskset.tsv"),sep="\t")
message("Secondary univariate-risk-set CZ collection complete: ",nrow(BEST)," ICDs")
