#!/usr/bin/env Rscript
# Collect cumulative PPC-removal/fixed-addback PREDICTION SECONDARY analysis.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=1L) stop("Usage: Rscript 04_collect_prediction_ppc_secondary.R config.R")
e <- new.env(parent=globalenv()); sys.source(normalizePath(args[1]),envir=e)
secondary_root <- get("PREDICTION_PPC_REPRESENTATION_ROOT",e)
primary_root <- get("PREDICTION_PRIMARY_ROOT",e)
max_ppc <- as.integer(get("MAX_PPC",e))
read_summaries <- function(root){
  ff <- if (dir.exists(file.path(root,"fits"))) list.files(file.path(root,"fits"),pattern="^summary\\.tsv$",recursive=TRUE,full.names=TRUE) else character()
  if (!length(ff)) return(data.table())
  rbindlist(lapply(ff,fread),fill=TRUE,use.names=TRUE)
}
sec <- read_summaries(secondary_root)
if (!nrow(sec)) stop("No PPC-representation prediction secondary fits under ",secondary_root)
sec <- sec[mode %in% c("residualized","residualized_plus_ppc") & k>=1L & k<=max_ppc]
pri <- read_summaries(primary_root)[mode=="full" & k==0L]
all <- rbindlist(list(pri,sec),fill=TRUE,use.names=TRUE)
all[, model_family := fifelse(mode=="full","full_K",fifelse(mode=="residualized","remainder_random_only","PPC_fixed_plus_remainder_random"))]
setorder(all,code,k,mode)
dir.create(file.path(secondary_root,"summary"),recursive=TRUE,showWarnings=FALSE)
fwrite(all,file.path(secondary_root,"summary","prediction_ppc_representation_grid.tsv"),sep="\t")
expected <- c("full:0",paste0("residualized:",seq_len(max_ppc)),paste0("residualized_plus_ppc:",seq_len(max_ppc)))
all[, model_key:=paste0(mode,":",k)]
complete_codes <- all[,.(n=uniqueN(model_key[model_key %in% expected])),by=code][n==length(expected),code]
common <- all[code %in% complete_codes]
fwrite(common,file.path(secondary_root,"summary","prediction_ppc_representation_grid_complete_diseases.tsv"),sep="\t")
if (nrow(common)) {
  ref <- common[mode=="full" & k==0L,.(code,R2_obs_full=R2_obs_predictor,R2_liab_full=R2_liab_predictor_direct_riskset)]
  gain <- merge(common,ref,by="code",all.x=TRUE,sort=FALSE)
  gain[,`:=`(
    delta_R2_obs_vs_full=R2_obs_predictor-R2_obs_full,
    delta_R2_liab_vs_full=R2_liab_predictor_direct_riskset-R2_liab_full,
    ratio_R2_obs_vs_full=ifelse(is.finite(R2_obs_full)&R2_obs_full>0,R2_obs_predictor/R2_obs_full,NA_real_),
    ratio_R2_liab_vs_full=ifelse(is.finite(R2_liab_full)&R2_liab_full>0,R2_liab_predictor_direct_riskset/R2_liab_full,NA_real_)
  )]
  fwrite(gain,file.path(secondary_root,"summary","prediction_ppc_representation_gain_vs_full.tsv"),sep="\t")
}
message("Collected PPC-representation prediction secondary grid; complete diseases: ",length(complete_codes))
