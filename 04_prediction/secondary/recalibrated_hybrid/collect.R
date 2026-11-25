#!/usr/bin/env Rscript
# Production algorithm retained; only code/input/output locations are changed.  Run in a
# compute allocation after tools/configure.sh and package initialization.
source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT"), "shared/section_paths.R"))
pd_require_compute()
pd_work_directory("04_prediction/secondary/recalibrated_hybrid")
# Evaluate frozen out-of-fold predictions using the Figure4c convention.
suppressPackageStartupMessages(library(data.table))
source(pd_code_file("shared/marginal_interval_prediction.R"))
czroot <- pd_result_file("04_prediction/secondary/refitted_CZ_panels")
a <- readRDS(file.path(czroot, "inputs.rds"))$a
codes <- fread(file.path(czroot, "tasks.tsv"))$code
rows <- list()
for (cd in codes) {
  fit <- readRDS(file.path(czroot, "fits", paste0(cd, ".rds")))
  recal <- readRDS(file.path("fits", paste0(cd, ".rds")))
  stopifnot(identical(as.character(recal$eid), as.character(a$eid)), identical(as.integer(recal$fold),
    as.integer(a$fold)), all(recal$y == fit$y))
  stopifnot(identical(as.character(fit$eid), as.character(a$eid)), identical(as.integer(fit$fold),
    as.integer(a$fold)))
  old <- fread(file.path(pd_result_file("04_prediction/primary/clinical_comparison/fits"), cd,
    "crossfit_predictions.tsv.gz"), colClasses = list(character = "eid"))
  j <- match(as.character(a$eid), old$eid)
  stopifnot(!anyNA(j))
  pred <- cbind(as.matrix(old[j, .(baseline, baseline_sparse, baseline_HYBRID)]), baseline_CZ_refit = fit$pred,
    baseline_HYBRID_recalibrated = recal$pred)
  y <- fit$y
  raw <- a$Y[[cd]]
  stopifnot(all(y == raw[, 3] - raw[, 1]), all(is.finite(pred)))
  for (b in 0:50) {
    keep <- b == 0L | a$group != b
    mult <- marginal_interval_prediction_multiplier(sum(raw[keep, 1]), sum(y[keep]), sum(keep))
    r2 <- drop(cor(y[keep], pred[keep, , drop = FALSE]))^2
    rows[[paste(cd, b)]] <- data.table(code = cd, replicate = b, method = colnames(pred), R2_observed = r2,
      R2 = r2 * mult, scale = mult, n_incident = sum(y[keep]))
  }
}
x <- rbindlist(rows)
stopifnot(nrow(x) == 26L * 51L * 5L, all(is.finite(x$R2)), !anyDuplicated(x[, .(code, replicate,
  method)]))
# Certify that this new collector reproduces all saved Figure4c evaluations.
reference <- fread(pd_result_file("04_prediction/primary/clinical_comparison/jackknife_replicates.tsv"))
check <- merge(x[method != "baseline_CZ_refit"], reference[, .(code, replicate, method, R2)], by = c("code",
  "replicate", "method"), suffixes = c("_new", "_reference"))
stopifnot(nrow(check) == 26L * 51L * 3L, max(abs(check$R2_new - check$R2_reference)) < 1e-10)
fwrite(x, "jackknife_replicates.tsv", sep = "\t")
se <- function(v) {
  stopifnot(length(v) == 50L)
  sqrt(49/50 * sum((v - mean(v))^2))
}
disease <- x[, .(estimate = R2[replicate == 0], SE = se(R2[replicate > 0])), by = .(code, method)]
fwrite(disease, "disease_summary.tsv", sep = "\t")
w <- x[, .(R2 = weighted.mean(R2, n_incident)), by = .(replicate, method)]
s <- w[, .(estimate = R2[replicate == 0], SE = se(R2[replicate > 0])), by = method]
fwrite(s, "weighted_summary.tsv", sep = "\t")
wide <- dcast(x, code + replicate + n_incident ~ method, value.var = "R2")
contrasts <- list(c("baseline_HYBRID_recalibrated", "baseline_CZ_refit"), c("baseline_HYBRID_recalibrated",
  "baseline_HYBRID"), c("baseline_HYBRID_recalibrated", "baseline_sparse"), c("baseline_CZ_refit",
  "baseline_sparse"), c("baseline_HYBRID_recalibrated", "baseline"))
paired <- list()
dpaired <- list()
for (k in seq_along(contrasts)) {
  target <- contrasts[[k]][1]
  ref <- contrasts[[k]][2]
  temp <- copy(wide)
  temp[, delta := temp[[target]] - temp[[ref]]]
  weighted <- temp[, .(delta = weighted.mean(delta, n_incident)), by = replicate]
  paired[[k]] <- data.table(target = target, reference = ref, estimate = weighted$delta[weighted$replicate ==
    0], SE = se(weighted$delta[weighted$replicate > 0]))
  dt <- temp[, .(estimate = delta[replicate == 0], SE = se(delta[replicate > 0])), by = code]
  dt[, `:=`(target = target, reference = ref, p = 2 * pnorm(-abs(estimate/SE)))]
  dt[, q := p.adjust(p, "BH")]
  dpaired[[k]] <- dt
}
p <- rbindlist(paired)
p[, p := 2 * pnorm(-abs(estimate/SE))]
fwrite(p, "paired_weighted_comparisons.tsv", sep = "\t")
fwrite(rbindlist(dpaired), "paired_disease_comparisons.tsv", sep = "\t")
writeLines("PASS:26 refitted CZ and recalibrated BLUP+FE predictions, exact original baseline and all3978 Figure4c resample values reproduced. Conditional participant jackknife; models not retrained within deletions.",
  "COMPLETE")
print(s)
print(p)
