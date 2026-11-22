#!/usr/bin/env Rscript
# Evaluate frozen Figure 4c predictions on the directly interpretable AUC scale.
# Inputs stay in the approved environment; outputs are disease-level summaries.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) stop("Usage: prediction_auc.R analysis_bundle.rds clinical_results_root current_Fig4c.tsv output_directory")
analysis <- readRDS(args[1])
clinical_root <- normalizePath(args[2], mustWork = TRUE)
reference <- fread(args[3])
output <- args[4]
stopifnot(nrow(reference) == 26L, !anyDuplicated(reference$code),
          all(reference$code %in% analysis$codes), setequal(analysis$group, 1:50))
methods <- c("baseline", "baseline_HYBRID", "baseline_sparse")

# AUC is the probability that a case has a larger score than a noncase,
# with half credit for ties. Scores are never re-oriented using test labels.
auc <- function(outcome, score) {
  stopifnot(length(outcome) == length(score), all(outcome %in% 0:1), all(is.finite(score)))
  cases <- sum(outcome)
  noncases <- length(outcome) - cases
  if (!cases || !noncases) return(NA_real_)
  (sum(rank(score, ties.method = "average")[outcome == 1]) - cases * (cases + 1) / 2) / (cases * noncases)
}
jackknife_se <- function(values) {
  stopifnot(length(values) == 50L, all(is.finite(values)))
  sqrt(49/50 * sum((values - mean(values))^2))
}
rows <- list()
checks <- list()
for (disease_code in sort(reference$code)) {
  evaluations <- readRDS(file.path(clinical_root, "fits", disease_code, "evaluation.rds"))
  diagnoses <- analysis$Y[[disease_code]]
  stopifnot(all(methods %in% colnames(evaluations$pred)),
            length(evaluations$y) == length(analysis$eid),
            identical(as.numeric(evaluations$y), as.numeric(diagnoses[, 3] - diagnoses[, 1])))
  # Recover the reported liability R2 from the same predictions as a control.
  # This verifies that the AUC comparison uses the exact Figure 4c scores.
  p <- mean(evaluations$y)
  derivative <- dnorm(qnorm(1 - mean(diagnoses[, 3]))) - dnorm(qnorm(1 - mean(diagnoses[, 1])))
  multiplier <- p * (1-p) / derivative^2
  for (method in methods) {
    expected <- reference[code == disease_code][[method]]
    observed <- cor(evaluations$y, evaluations$pred[, method])^2 * multiplier
    stopifnot(length(expected) == 1L, abs(expected - observed) < 1e-10)
    checks[[length(checks)+1L]] <- data.table(code=disease_code,method=method,Figure4c_R2_error=observed-expected)
  }
  # The primary comparison uses precisely the Figure 4c evaluation cohort.
  # Also report a disease-free-baseline subset, labeled as a sensitivity.
  for (cohort in c("Figure4c_full_cohort", "baseline_disease_free_sensitivity")) {
    eligible <- if (cohort == "Figure4c_full_cohort") rep(TRUE, nrow(diagnoses)) else diagnoses[, 1] == 0
    for (deletion in 0:50) {
      retained <- eligible & (deletion == 0L | analysis$group != deletion)
      outcome <- evaluations$y[retained]
      for (method in methods) {
        rows[[length(rows)+1L]] <- data.table(
          code=disease_code,cohort=cohort,replicate=deletion,method=method,
          N=sum(retained),n_incident=sum(outcome),AUC=auc(outcome,evaluations$pred[retained,method])
        )
      }
    }
  }
  message("Evaluated ", disease_code)
}
replicates <- rbindlist(rows)
stopifnot(all(is.finite(replicates$AUC)), all(replicates$AUC >= 0 & replicates$AUC <= 1),
          !anyDuplicated(replicates[,.(code,cohort,replicate,method)]))
disease <- replicates[,.(estimate=AUC[replicate==0],SE=jackknife_se(AUC[replicate!=0])),by=.(code,cohort,method)]
weighted <- replicates[,.(AUC=weighted.mean(AUC,n_incident)),by=.(cohort,replicate,method)]
summary <- weighted[,.(estimate=AUC[replicate==0],SE=jackknife_se(AUC[replicate!=0])),by=.(cohort,method)]
wide <- dcast(weighted,cohort+replicate~method,value.var='AUC')
wide[,`:=`(hybrid_gain=baseline_HYBRID-baseline,sparse_gain=baseline_sparse-baseline,
            hybrid_minus_sparse=baseline_HYBRID-baseline_sparse)]
contrasts <- melt(wide,id.vars=c('cohort','replicate'))[,.(estimate=value[replicate==0],
  SE=jackknife_se(value[replicate!=0])),by=.(cohort,variable)]
contrasts[,p:=2*pnorm(-abs(estimate/SE))]
dir.create(output,recursive=TRUE,showWarnings=FALSE)
fwrite(replicates,file.path(output,'replicates.tsv'),sep='\t')
fwrite(disease,file.path(output,'disease_estimates.tsv'),sep='\t')
fwrite(summary,file.path(output,'weighted_summary.tsv'),sep='\t')
fwrite(contrasts,file.path(output,'paired_comparisons.tsv'),sep='\t')
fwrite(rbindlist(checks),file.path(output,'score_reproduction.tsv'),sep='\t')
writeLines(c('AUC computed directly from pooled held-out scores; no liability transformation.',
 'Primary cohort matches Figure 4c, including prevalent participants as nonincident outcomes.',
 'Baseline-disease-free evaluation is a separately labeled sensitivity; predictors are unchanged.',
 'Means weighted by incident cases on the same 26 diseases. Paired differences recomputed per deletion.',
 '50 shared participant-jackknife deletions; uncertainty conditional on frozen predictors and score selection.'),
 file.path(output,'PROVENANCE.txt'))
writeLines('26 matched diseases; 3 predictors; 50 shared deletions; Figure 4c reproduction verified',file.path(output,'COMPLETE'))
print(summary)
