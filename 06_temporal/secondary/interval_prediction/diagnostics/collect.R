#!/usr/bin/env Rscript
# Production algorithm retained; only code/input/output locations are changed.  Run in a
# compute allocation after tools/configure.sh and package initialization.
source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT"), "shared/section_paths.R"))
pd_require_compute()
pd_work_directory("06_temporal/secondary/interval_prediction/diagnostics")
# Diagnose predictor-target versus evaluation-interval differences.
suppressPackageStartupMessages(library(data.table))
stopifnot(file.exists("EVALUATIONS_COMPLETE"))
x <- rbindlist(lapply(list.files("disease_evaluations", pattern = "[.]tsv$", full.names = TRUE),
  fread))
stopifnot(nrow(x) == 114L * 51L * 8L, !anyDuplicated(x[, .(code, replicate, method, predictor_target,
  evaluation_interval)]))
fwrite(x, "all_evaluations.tsv", sep = "\t")
jkse <- function(v) {
  stopifnot(length(v) == 50)
  sqrt(49/50 * sum((v - mean(v))^2))
}
w <- x[, .(R2_liability = weighted.mean(R2_liability, weight), R2_observed = weighted.mean(R2_observed,
  weight), PDV = weighted.mean(PDV, weight), n_cases = sum(n_cases)), by = .(replicate, method,
  predictor_target, evaluation_interval)]
fwrite(w, "weighted_deletions.tsv", sep = "\t")
s <- w[, .(estimate = R2_liability[replicate == 0], SE = jkse(R2_liability[replicate > 0]), observed_estimate = R2_observed[replicate ==
  0], observed_SE = jkse(R2_observed[replicate > 0])), by = .(method, predictor_target, evaluation_interval)]
fwrite(s, "cross_interval_summary.tsv", sep = "\t")
# Compare both effect vectors AGAINST THE SAME outcome and liability factor.
contrasts <- list()
for (method_name in c("BLUP", "hybrid")) for (target in c("early", "late")) {
  z <- w[method == method_name & evaluation_interval == target]
  d <- dcast(z, replicate ~ predictor_target, value.var = "R2_liability")
  d[, delta := early - late]
  contrasts[[paste(method_name, target)]] <- data.table(method = method_name, evaluation_interval = target,
    contrast = "early_target_score_minus_late_target_score", estimate = d$delta[d$replicate ==
      0], SE = jkse(d$delta[d$replicate > 0]))
}
cross <- rbindlist(contrasts)
cross[, p := 2 * pnorm(-abs(estimate/SE))]
fwrite(cross, "paired_transfer_comparisons.tsv", sep = "\t")
# Descriptive aggregate decomposition with recovery defined only as a RATIO OF WEIGHTED MEANS.
# Each shared deletion recomputes the complete estimand.
diag <- w[predictor_target == evaluation_interval]
parts <- list()
for (method_name in c("BLUP", "hybrid")) {
  z <- diag[method == method_name]
  d <- merge(z[evaluation_interval == "early"], z[evaluation_interval == "late"], by = "replicate",
    suffixes = c("_early", "_late"))
  d[, `:=`(recovery_early = R2_liability_early/PDV_early, recovery_late = R2_liability_late/PDV_late)]
  d[, `:=`(accuracy_difference = R2_liability_early - R2_liability_late, amount_component = (recovery_early +
    recovery_late)/2 * (PDV_early - PDV_late), recovery_component = (PDV_early + PDV_late)/2 *
    (recovery_early - recovery_late), recovery_difference = recovery_early - recovery_late)]
  stopifnot(max(abs(d$accuracy_difference - d$amount_component - d$recovery_component)) < 1e-12)
  for (metric in c("accuracy_difference", "amount_component", "recovery_component", "recovery_difference")) {
    v <- d[[metric]]
    parts[[paste(method_name, metric)]] <- data.table(method = method_name, quantity = metric,
      estimate = v[d$replicate == 0], SE = jkse(v[d$replicate > 0]))
  }
}
parts <- rbindlist(parts)
parts[, p := 2 * pnorm(-abs(estimate/SE))]
fwrite(parts, "aggregate_PDVs_vs_recovery_decomposition.tsv", sep = "\t")
# Diagnose whether observed-scale versus liability-scale differences change direction. This
# does NOT establish that the calibration is incorrect.
scale_parts <- x[predictor_target == evaluation_interval]
scale_parts <- dcast(scale_parts, code + replicate + method + weight ~ evaluation_interval, value.var = c("R2_observed",
  "scale"))
scale_parts[, `:=`(observed_accuracy_component = (scale_early + scale_late)/2 * (R2_observed_early -
  R2_observed_late), calibration_component = (R2_observed_early + R2_observed_late)/2 * (scale_early -
  scale_late))]
p <- scale_parts[, .(observed_accuracy_component = weighted.mean(observed_accuracy_component, weight),
  calibration_component = weighted.mean(calibration_component, weight)), by = .(replicate, method)]
ss <- melt(p, id.vars = c("replicate", "method"), variable.name = "quantity", value.name = "value")[,
  .(estimate = value[replicate == 0], SE = jkse(value[replicate > 0])), by = .(method, quantity)]
fwrite(ss, "observed_vs_liability_decomposition.tsv", sep = "\t")
# Case-count and selected-K diagnostics are descriptive across diseases.  Individual recovery
# ratios here are NOT averaged into a main summary.
point <- x[replicate == 0 & method == "hybrid" & predictor_target == evaluation_interval]
disease <- dcast(point, code + weight ~ evaluation_interval, value.var = c("R2_liability", "R2_observed",
  "PDV", "n_cases", "scale"))
k <- fread("training_case_counts_and_K.tsv")[, .(mean_selected_K = mean(selected_k)), by = .(code,
  window)]
k <- dcast(k, code ~ window, value.var = "mean_selected_K")
setnames(k, c("early", "late"), c("mean_K_early", "mean_K_late"))
disease <- merge(disease, k, by = "code")
disease[, `:=`(delta_R2 = R2_liability_early - R2_liability_late, delta_PDV = PDV_early - PDV_late,
  log_case_ratio = log(n_cases_early/n_cases_late), pooled_recovery = (R2_liability_early + R2_liability_late)/(PDV_early +
    PDV_late))]
fwrite(disease, "disease_gap_diagnostics.tsv", sep = "\t")
assoc <- rbindlist(lapply(list(c("log_case_ratio", "delta_R2"), c("log_case_ratio", "delta_PDV"),
  c("delta_PDV", "pooled_recovery")), function(pair) {
  test <- cor.test(disease[[pair[1]]], disease[[pair[2]]], method = "spearman", exact = FALSE)
  data.table(variable_x = pair[1], variable_y = pair[2], n_diseases = nrow(disease), rho = unname(test$estimate),
    p = test$p.value)
}))
fwrite(assoc, "descriptive_disease_associations.tsv", sep = "\t")
writeLines(c("Cross-interval scores were already out-of-fold; all original diagonal metrics replayed before cross-evaluation.",
  "Both targeted predictors arise from joint trivariate fits including both outcomes, not disjoint early/late training samples.",
  "Transfer asymmetry is diagnostic, not proof of finite-sample error or causal temporal change.",
  "Primary disease set114 and0-10incident weights held common across every cell; weights recomputed per shared deletion.",
  "Uncertainty conditional on fitted scores; PDV and calibration resample values reused from validated joint outputs.",
  "Aggregate decomposition is an algebraic description, not causal attribution; recovery uses ratios of weighted means."),
  "PROVENANCE.txt")
writeLines("Complete cross-interval diagnostics and paired50-group uncertainty.", "COMPLETE")
print(s)
print(cross)
print(parts)

source(pd_code_file("06_temporal/secondary/interval_prediction/diagnostics/validate.R"))
