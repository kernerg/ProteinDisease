#!/usr/bin/env Rscript
# Verify shared-resample identities and generate the fixed-score interval contrasts.
suppressPackageStartupMessages(library(data.table))
p <- paste0(getwd(), "/")
x <- fread(paste0(p, "all_evaluations.tsv"))
w <- fread(paste0(p, "weighted_deletions.tsv"))
v <- fread(paste0(p, "diagonal_replay_validation.tsv"))
stopifnot(nrow(x) == 114L * 51L * 8L, nrow(v) == 114L, all(v$passed), max(v$max_diagonal_replay_error) <
  1e-08)
recalculated <- x[, .(check = weighted.mean(R2_liability, weight)), by = .(replicate, method, predictor_target,
  evaluation_interval)]
z <- merge(w, recalculated, by = c("replicate", "method", "predictor_target", "evaluation_interval"))
stopifnot(max(abs(z$R2_liability - z$check)) < 1e-12)
se <- function(v) sqrt(49/50 * sum((v - mean(v))^2))
saved <- fread(paste0(p, "cross_interval_summary.tsv"))
ss <- w[, .(estimate = R2_liability[replicate == 0], SE = se(R2_liability[replicate > 0])), by = .(method,
  predictor_target, evaluation_interval)]
z <- merge(saved, ss, by = c("method", "predictor_target", "evaluation_interval"))
stopifnot(max(abs(z$estimate.x - z$estimate.y)) < 1e-12, max(abs(z$SE.x - z$SE.y)) < 1e-12)
# Paired early-minus-late outcomes holding the chosen score fixed.
contrast <- rbindlist(lapply(c("early", "late"), function(target) {
  z <- dcast(w[method == "hybrid" & predictor_target == target], replicate ~ evaluation_interval,
    value.var = "R2_liability")
  z[, delta := early - late]
  data.table(predictor_target = target, difference_pp = 100 * z$delta[z$replicate == 0], SE_pp = 100 *
    se(z$delta[z$replicate > 0]))
}))
contrast[, p := 2 * pnorm(-abs(difference_pp/SE_pp))]
fwrite(contrast, paste0(p, "fixed_predictor_interval_contrasts.tsv"), sep = "\t")
parts <- fread(paste0(p, "aggregate_PDVs_vs_recovery_decomposition.tsv"))
for (method_name in c("BLUP", "hybrid")) {
  a <- parts[method == method_name]
  stopifnot(abs(a[quantity == "accuracy_difference", estimate] - sum(a[quantity %in% c("amount_component",
    "recovery_component"), estimate])) < 1e-12)
}
cat("PASS: all114 diseases and51 shared deletions; original diagonals replay; weighted means, paired SEs and decomposition identities.\n")
print(contrast)
