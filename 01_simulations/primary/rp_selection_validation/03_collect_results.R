#!/usr/bin/env Rscript
# Collect the completed binary-disease simulations used to validate selection correction.
# This stage reads saved fits; it does not generate outcomes or refit REML models.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=3L) stop('Usage: Rscript 03_collect_results.R ANALYTICAL_RESULTS.tsv TASKS.tsv OUTPUT_DIRECTORY')

# 1. Read the normalized point estimates and their original simulation settings.
# The analytical results preserve the final point estimates while adding SEs for
# the complete selection-corrected functional, rather than the uncorrected rP.
fits <- fread(args[1])
tasks <- fread(args[2])
required <- c('id','task_id','true_r','estimate','SE','status','normalization_version','SE_method')
if (!all(required %in% names(fits))) stop('Missing corrected-estimator fields.')
stopifnot(nrow(fits)==600L, !anyDuplicated(fits$id), !anyDuplicated(fits$task_id),
          all(fits$status=='passed'), all(is.finite(fits$estimate)),
          all(is.finite(fits$SE) & fits$SE>0),
          all(fits$normalization_version=='adjusted_observed_variance_v1'),
          all(fits$SE_method=='conditional_full_selection_functional_delta'))

# 2. Join by the original task identifier, not by row order. Some original
# campaigns contain extra replicates; this corrected campaign uses 100 per rP.
settings <- tasks[,.(task_id,scenario_id,replicate_id=replicate,seed,
                     pdv_early,pdv_late,p_early_cond,p_late_cond,K0,gamma,
                     generating_rP,residual_r)]
stopifnot(!anyDuplicated(settings$task_id))
results <- merge(fits,settings,by='task_id',all.x=TRUE,sort=FALSE)
stopifnot(nrow(results)==600L,all(results$true_r==results$generating_rP),
          all(results$pdv_early==.2 & results$pdv_late==.2),
          all(results$K0==.05 & results$p_early_cond==.05 & results$p_late_cond==.05))
counts <- results[,.N,by=true_r]
stopifnot(nrow(counts)==6L,all(counts$N==100L),
          identical(sort(counts$true_r),c(0,.5,.8,.95,.99,1)))

# 3. Record explicit estimator names so the main figure cannot silently read
# Gaussian validation results or a raw, uncorrected correlation instead.
results[,`:=`(family='rp_binary_selection_corrected',
              estimator='complete_selection_functional_one_step',
              true_value=true_r,fit_ok=TRUE)]
setorder(results,true_r,replicate_id)
dir.create(args[3],recursive=TRUE,showWarnings=FALSE)
fwrite(results,file.path(args[3],'corrected_results.tsv'),sep='\t')
fwrite(counts[order(true_r)],file.path(args[3],'replicate_counts.tsv'),sep='\t')
cat('Collected 600 normalized selection-corrected binary-disease estimates.\n')
