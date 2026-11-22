#!/usr/bin/env Rscript
# Collect clinical-only, clinical+CZ and clinical+BLUP+FE prediction accuracy.
# Run from PD_RUN_ROOT after clinical-fit has saved held-out predictions.
# This script reuses fitted predictions: it does not retrain models.
# Total predictions include clinical effects, so calibration is marginal.

suppressPackageStartupMessages(library(data.table))
stopifnot(file.exists('04_prediction/primary/clinical_comparison/POINTS_COMPLETE'))
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'), 'shared/marginal_interval_prediction.R'))
# 1. Load aligned diagnoses and the shared participant-deletion groups.
# The point table identifies the 26 matched diseases and three predictors.
a <- readRDS(Sys.getenv("PD_ANALYSIS_BUNDLE"))
root <- '04_prediction/primary/clinical_comparison'
point <- fread(file.path(root,'point_estimates.tsv'))
codes <- sort(unique(point$code))
stopifnot(length(codes)==26L)
rows <- list()
# 2. Evaluate the same frozen predictions in the full sample (replicate 0)
# and after each of the 50 shared deletions. Diagnosis frequencies and the
# marginal interval multiplier are re-estimated on the retained participants.
for (code in codes) {
  z <- readRDS(file.path(root,'fits',code,'evaluation.rds'))
  diagnoses <- a$Y[[code]]
  stopifnot(nrow(diagnoses) == length(z$y), all(is.finite(z$pred)),
            all(z$y == diagnoses[, 3] - diagnoses[, 1]))
  for (b in 0:50) {
    keep <- b == 0L | a$group != b
    # Recompute both marginal threshold boundaries and the incident
    # frequency after dropping a shared participant group.
    scale <- marginal_interval_prediction_multiplier(
      sum(diagnoses[keep, 1]), sum(z$y[keep]), sum(keep)
    )
    r2 <- drop(cor(z$y[keep],z$pred[keep,,drop=FALSE]))^2*scale
    rows[[paste(code,b)]] <- data.table(
      code = code, replicate = b, method = colnames(z$pred),
      R2 = r2, n_incident = sum(z$y[keep]), scale = scale,
      N = sum(keep), n_prevalent = sum(diagnoses[keep, 1]),
      n_cumulative = sum(diagnoses[keep, 3]), observed = r2 / scale
    )
  }
}
reps <- rbindlist(rows)
stopifnot(!anyDuplicated(reps[,.(code,replicate,method)]),all(is.finite(reps$R2)))
check <- merge(reps[replicate==0],point,by=c('code','method'))
stopifnot(max(abs(check$R2-check$R2_liability))<1e-10)
fwrite(reps,file.path(root,'jackknife_replicates.tsv'),sep='\t')
# 3. Use the same collector for freshly evaluated and previously saved scores.
# Keeping summary calculations in one place prevents figure/table divergence.
source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT"),
                 "04_prediction/primary/clinical/summarize.R"))
print(summarize_clinical_predictions(reps, root))
