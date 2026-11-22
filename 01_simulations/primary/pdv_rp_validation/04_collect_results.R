#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)<1L || length(args)>2L) stop("Usage: Rscript 04_collect_results.R config.R [DESIGN]")
config_file <- normalizePath(args[1]); design <- if(length(args)==2L)tolower(args[2]) else "pilot"
this_file <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1]); here <- dirname(normalizePath(this_file))
source(file.path(here, "..", "..", "shared", "simulation_helpers.R")); cfg <- sim_read_config(config_file)
rdir <- sim_result_dir(cfg,design); sdir <- sim_summary_dir(cfg,design); dir.create(sdir,recursive=TRUE,showWarnings=FALSE)
files <- list.files(rdir,pattern="^rep_[0-9]+\\.tsv$",recursive=TRUE,full.names=TRUE)
if (!length(files)) stop("No simulation result TSV files under ",rdir)
all <- rbindlist(lapply(files,function(f)tryCatch(fread(f),error=function(e)NULL)),fill=TRUE,use.names=TRUE)
if (!nrow(all)) stop("No readable simulation results")
all[,valid:=isTRUE(fit_ok) & is.finite(estimate)]
# isTRUE is scalar; explicitly vectorize fit status.
all[,valid:=as.logical(fit_ok) & is.finite(estimate)]

sumtab <- all[,{
  v <- estimate[valid]
  b <- bias[valid]
  list(
    n_rows=.N,n_valid=length(v),valid_fraction=mean(valid),
    true_value=unique(true_value)[1],mean_estimate=if(length(v))mean(v) else NA_real_,
    sd_estimate=if(length(v)>1)sd(v) else NA_real_,
    mean_bias=if(length(b))mean(b) else NA_real_,
    mcse_bias=if(length(b)>1)sd(b)/sqrt(length(b)) else NA_real_,
    rmse=if(length(b))sqrt(mean(b^2)) else NA_real_,
    median_estimate=if(length(v))median(v) else NA_real_,
    q025=if(length(v))quantile(v,.025,names=FALSE) else NA_real_,
    q975=if(length(v))quantile(v,.975,names=FALSE) else NA_real_,
    mean_cor_GE_full=if("cor_GE_full"%in%names(.SD))mean(cor_GE_full,na.rm=TRUE) else NA_real_,
    mean_cor_GE_selected=if("cor_GE_selected"%in%names(.SD))mean(cor_GE_selected,na.rm=TRUE) else NA_real_,
    rejection_rate_r1=if("reject_r_equal_1_005"%in%names(.SD) && any(!is.na(reject_r_equal_1_005)))mean(as.logical(reject_r_equal_1_005),na.rm=TRUE) else NA_real_,
    rejection_mcse=if("reject_r_equal_1_005"%in%names(.SD) && sum(!is.na(reject_r_equal_1_005))>0) {
      p<-mean(as.logical(reject_r_equal_1_005),na.rm=TRUE); sqrt(p*(1-p)/sum(!is.na(reject_r_equal_1_005)))
    } else NA_real_
  )
},by=.(design,scenario_id,family,primary_validation,architecture,estimand,estimator,pdv_true,pdv_early,pdv_late,rp_true,K0,gamma,residual_r)]

scenario <- all[,.(n_result_rows=.N,n_replicates=uniqueN(replicate_id),n_valid_rows=sum(valid),valid_row_fraction=mean(valid)),
                by=.(design,scenario_id,family,primary_validation,architecture,pdv_true,pdv_early,pdv_late,rp_true,K0,gamma,residual_r)]
fwrite(all,file.path(sdir,"all_results.tsv"),sep="\t")
fwrite(sumtab,file.path(sdir,"estimator_summary.tsv"),sep="\t")
fwrite(scenario,file.path(sdir,"scenario_summary.tsv"),sep="\t")

# Canonical manuscript-facing PDV-estimator validation files.  The historical
# combined workflow also contains older rP scenarios; preserve them in the
# legacy all_results/estimator_summary files for provenance, but exclude them
# from the canonical PDV branch used by the paper.
pdv_all <- all[family=="pdv_age_linear"]
pdv_sum <- sumtab[family=="pdv_age_linear"]
pdv_scenario <- scenario[family=="pdv_age_linear"]
fwrite(pdv_all,file.path(sdir,"pdv_estimator_validation_results.tsv"),sep="\t")
fwrite(pdv_sum,file.path(sdir,"pdv_estimator_validation_summary.tsv"),sep="\t")
fwrite(pdv_scenario,file.path(sdir,"pdv_estimator_validation_scenarios.tsv"),sep="\t")

cat("Collected ",uniqueN(all$replicate_id)," replicate IDs across ",uniqueN(all$scenario_id)," historical scenarios\n",sep="")
cat("Canonical PDV estimator rows: ",nrow(pdv_all),"\n",sep="")
cat("Summary: ",sdir,"\n",sep="")
