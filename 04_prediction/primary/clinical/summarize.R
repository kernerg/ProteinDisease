# Summarize already evaluated clinical predictions. No models are fitted here.
# Each row of evaluations is one disease, predictor and shared deletion.
# Replicate 0 is the full sample; replicates 1–50 delete participant groups.

summarize_clinical_predictions <- function(evaluations, output_directory) {
  required <- c("code", "replicate", "method", "R2", "n_incident", "scale")
  if (!all(required %in% names(evaluations))) {
    stop("Clinical evaluation table lacks: ", paste(setdiff(required, names(evaluations)), collapse = ", "))
  }
  methods <- c("baseline", "baseline_sparse", "baseline_HYBRID")
  stopifnot(data.table::uniqueN(evaluations$code) == 26L,
            setequal(evaluations$method, methods),
            all(is.finite(evaluations$R2)),
            all(is.finite(evaluations$scale)), all(evaluations$scale > 0),
            all(is.finite(evaluations$n_incident)), all(evaluations$n_incident > 0),
            !anyDuplicated(evaluations[, .(code, replicate, method)]))
  coverage <- evaluations[, .(complete = identical(sort(replicate), 0:50)), by = .(code, method)]
  stopifnot(all(coverage$complete), nrow(coverage) == 26L * 3L)
  # All compared predictors must have the same participants, weights and
  # liability multiplier in a particular disease/deletion comparison.
  alignment <- evaluations[, .(counts = data.table::uniqueN(n_incident),
                                multipliers = data.table::uniqueN(scale)), by = .(code, replicate)]
  stopifnot(all(alignment$counts == 1L), all(alignment$multipliers == 1L))

  # When count metadata are available, independently check the calibration.
  # Historical audit files can contain old and new R2 columns side by side;
  # their original conditional R2 must never be treated as total marginal R2.
  count_columns <- c("N", "n_prevalent", "n_cumulative", "observed")
  if (all(count_columns %in% names(evaluations))) {
    stopifnot(all(evaluations$n_cumulative - evaluations$n_prevalent == evaluations$n_incident))
    incident_fraction <- evaluations$n_incident / evaluations$N
    derivative <- dnorm(qnorm(1 - evaluations$n_cumulative / evaluations$N)) -
                  dnorm(qnorm(1 - evaluations$n_prevalent / evaluations$N))
    marginal_multiplier <- incident_fraction * (1 - incident_fraction) / derivative^2
    stopifnot(all(is.finite(marginal_multiplier)),
              max(abs(evaluations$scale - marginal_multiplier)) < 1e-10,
              max(abs(evaluations$R2 - evaluations$observed * marginal_multiplier)) < 1e-10)
  }

  # 1. Estimate disease-specific accuracy and its conditional jackknife SE.
  # Sorting inside the check above guarantees coverage; the SE uses all 50
  # shared deletions and does not assume diseases are independent.
  jackknife_se <- function(values) {
    stopifnot(length(values) == 50L, all(is.finite(values)))
    sqrt(49 / 50 * sum((values - mean(values))^2))
  }
  disease <- evaluations[, .(estimate = R2[replicate == 0],
                             SE = jackknife_se(R2[replicate != 0])), by = .(code, method)]

  # 2. Compare full-proteome and sparse predictors within each deletion.
  # Computing the difference first retains their covariance in the SE.
  paired <- data.table::dcast(evaluations, code + replicate + n_incident ~ method, value.var = "R2")
  paired[, delta := baseline_HYBRID - baseline_sparse]
  tests <- paired[, .(delta = delta[replicate == 0],
                      SE = jackknife_se(delta[replicate != 0])), by = code]
  tests[, p := 2 * pnorm(-abs(delta / SE))]
  tests[SE == 0 & delta == 0, p := 1]
  tests[, q := p.adjust(p, method = "BH")]
  figure <- data.table::dcast(evaluations[replicate == 0],
                            code + n_incident + scale ~ method, value.var = "R2")
  figure <- merge(figure, tests, by = "code")
  figure[, analysis := "expanded_clinical_baseline_first_native_addback"]

  # 3. Weight diseases by incident cases, separately in each deletion.
  # Relative gains are ratios of these weighted means, never averages of
  # disease-specific ratios. Both predictors use the same diseases/weights.
  weighted <- evaluations[, .(R2 = weighted.mean(R2, n_incident)), by = .(replicate, method)]
  weighted_summary <- weighted[, .(estimate = R2[replicate == 0],
                                    SE = jackknife_se(R2[replicate != 0])), by = method]
  comparisons <- data.table::dcast(weighted, replicate ~ method, value.var = "R2")
  comparisons[, `:=`(
    hybrid_gain = baseline_HYBRID - baseline,
    sparse_gain = baseline_sparse - baseline,
    hybrid_relative_gain = (baseline_HYBRID - baseline) / baseline,
    sparse_relative_gain = (baseline_sparse - baseline) / baseline,
    hybrid_sparse_difference = baseline_HYBRID - baseline_sparse
  )]
  contrasts <- data.table::melt(comparisons, id.vars = "replicate")
  contrasts <- contrasts[, .(estimate = value[replicate == 0],
                             SE = jackknife_se(value[replicate != 0])), by = variable]
  contrasts[, p := 2 * pnorm(-abs(estimate / SE))]

  # 4. Save numerical results at full precision. These files feed both the
  # figure and supplementary table; neither should recalculate the science.
  dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
  save_table <- function(table, filename) {
    data.table::fwrite(table, file.path(output_directory, filename), sep = "\t")
  }
  save_table(disease, "disease_summary.tsv")
  save_table(figure, "Fig4c_baseline_augmented_liability.tsv")
  save_table(weighted_summary, "weighted_summary.tsv")
  save_table(contrasts, "weighted_comparisons.tsv")
  writeLines(c(
    "Total clinical-inclusive predictions use the marginal 0–10-year interval calibration.",
    "50 shared participant-jackknife deletions; fitted models and medication selection remain fixed.",
    "Diagnosis frequencies, liability multipliers and incident-case weights were recomputed during evaluation.",
    "Paired differences and ratios of weighted means are recomputed within each deletion."
  ), file.path(output_directory, "UNCERTAINTY_PROVENANCE.txt"))
  writeLines("26 matched diseases and 50 shared conditional jackknife deletions validated",
             file.path(output_directory, "COMPLETE"))
  invisible(weighted_summary)
}
