#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly=TRUE)
if (length(args)<1L || length(args)>2L)
  stop("Usage: Rscript 03_collect_results.R config.R [pilot|full]")
config_file <- normalizePath(args[1])
design <- if (length(args)==2L) tolower(args[2]) else "full"

this_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])
here <- dirname(normalizePath(this_file))
source(file.path(here, "..", "..", "shared", "simulation_helpers.R"))
cfg <- sim_read_config(config_file)

root <- file.path(cfg$SIMULATION_PDV_AGE_R2_ROOT, design)
rdir <- file.path(root, "results")
sdir <- file.path(root, "summary")
dir.create(sdir, recursive=TRUE, showWarnings=FALSE)

files <- list.files(rdir, pattern="^rep_[0-9]+\\.tsv$", recursive=TRUE, full.names=TRUE)
if (!length(files)) stop("No age-liability simulation results under ", rdir)
all <- rbindlist(lapply(files, function(f) tryCatch(fread(f), error=function(e) NULL)), fill=TRUE, use.names=TRUE)
if (!nrow(all)) stop("No readable age-liability simulation results")

need <- c("fit_ok","estimate","pdv_true","age_r2_true","liability_scale_0to10",
          "prevalence_C0","prevalence_C10","replicate_id","scenario_id")
miss <- setdiff(need, names(all))
if (length(miss)) stop("Age-liability replicate files lack columns: ", paste(miss, collapse=", "))

all[, valid := as.logical(fit_ok) & is.finite(estimate)]

# Existing replicate files contain the age-aware liability-scale PDV and its
# age-aware multiplier.  Recover the observed-scale PDV, then apply the exact
# age-invariant multiplier to the SAME REML fit.  No simulation/refit is needed.
all[, pdv_observed := fifelse(
  valid & is.finite(liability_scale_0to10) & liability_scale_0to10 > 0,
  estimate / liability_scale_0to10,
  NA_real_
)]

all[, incident_sample_fraction := prevalence_C10 - prevalence_C0]
all[, `:=`(
  K_start = prevalence_C0,
  K_end = prevalence_C10
)]
all[, D_age_invariant := dnorm(qnorm(1-K_end)) - dnorm(qnorm(1-K_start))]
all[, liability_scale_age_invariant := fifelse(
  is.finite(incident_sample_fraction) & incident_sample_fraction > 0 & incident_sample_fraction < 1 &
  is.finite(D_age_invariant) & abs(D_age_invariant) > 0,
  incident_sample_fraction^2 * (1-incident_sample_fraction)^2 /
    (incident_sample_fraction * (1-incident_sample_fraction) * D_age_invariant^2),
  NA_real_
)]

common_cols <- setdiff(names(all), c("estimate","bias","squared_error","valid"))
A <- copy(all)
A[, `:=`(
  liability_transform = "age_aware",
  liability_scale_used = liability_scale_0to10,
  estimate_transform = estimate,
  transform_valid = valid & is.finite(liability_scale_0to10) & liability_scale_0to10 > 0
)]
I <- copy(all)
I[, `:=`(
  liability_transform = "age_invariant",
  liability_scale_used = liability_scale_age_invariant,
  estimate_transform = pdv_observed * liability_scale_age_invariant,
  transform_valid = valid & is.finite(pdv_observed) & is.finite(liability_scale_age_invariant) & liability_scale_age_invariant > 0
)]
L <- rbindlist(list(A, I), fill=TRUE, use.names=TRUE)
L[, `:=`(
  estimate = estimate_transform,
  bias = estimate_transform - pdv_true,
  squared_error = (estimate_transform - pdv_true)^2,
  valid = transform_valid
)]
L[, c("estimate_transform","transform_valid") := NULL]

summarize_one <- function(D) {
  v <- D$estimate[D$valid]
  b <- D$bias[D$valid]
  mcse <- if (length(v)>1L) sd(v)/sqrt(length(v)) else NA_real_
  list(
    n_replicates=uniqueN(D$replicate_id),
    n_valid=length(v),
    valid_fraction=mean(D$valid),
    pdv_true=unique(D$pdv_true)[1],
    mean_estimate=if(length(v)) mean(v) else NA_real_,
    sd_estimate=if(length(v)>1L) sd(v) else NA_real_,
    mcse_mean=mcse,
    ci95_mean_lower=if(is.finite(mcse)) mean(v)-1.96*mcse else NA_real_,
    ci95_mean_upper=if(is.finite(mcse)) mean(v)+1.96*mcse else NA_real_,
    mean_bias=if(length(b)) mean(b) else NA_real_,
    rmse=if(length(b)) sqrt(mean(b^2)) else NA_real_,
    mean_realized_age_r2=mean(D$realized_age_r2_total,na.rm=TRUE),
    mean_realized_pdv=mean(D$realized_pdv_full,na.rm=TRUE),
    mean_gamma_true=mean(D$gamma_true,na.rm=TRUE),
    mean_gamma_hat=mean(D$gamma_hat,na.rm=TRUE),
    mean_prevalence_C0=mean(D$prevalence_C0,na.rm=TRUE),
    mean_prevalence_C10=mean(D$prevalence_C10,na.rm=TRUE),
    mean_incident_risk_0to10=mean(D$incident_risk_0to10,na.rm=TRUE),
    mean_n_incident_0to10=mean(D$n_incident_0to10,na.rm=TRUE),
    mean_liability_scale=mean(D$liability_scale_used[D$valid],na.rm=TRUE)
  )
}

summary_long <- L[, summarize_one(.SD), by=.(design, age_r2_true, scenario_id, liability_transform)]
setorder(summary_long, age_r2_true, liability_transform)
summary_age_aware <- summary_long[liability_transform=="age_aware"]

# Keep legacy filenames for backwards compatibility and add canonical files
# that explicitly contain both transforms.
fwrite(all, file.path(sdir,"all_results.tsv"), sep="\t")
fwrite(summary_age_aware, file.path(sdir,"age_r2_pdv_recovery_summary.tsv"), sep="\t")
fwrite(L, file.path(sdir,"all_results_by_liability_transform.tsv"), sep="\t")
fwrite(summary_long, file.path(sdir,"age_liability_transform_summary.tsv"), sep="\t")

print(summary_long[, .(
  age_r2_true, liability_transform, n_valid, pdv_true,
  mean_estimate, mcse_mean, mean_bias, mean_realized_age_r2
)])
cat("Collected ", nrow(all), " replicate fits across ", uniqueN(all$scenario_id),
    " age-R2 settings; evaluated both liability transforms without refitting.\n", sep="")
cat("Canonical summary: ", file.path(sdir,"age_liability_transform_summary.tsv"), "\n", sep="")
