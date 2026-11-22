# Convert shared-deletion weighted modality estimates to reported summaries.
# The fit collector must first verify the same diseases and weights in every
# compared model. This helper can then be replayed without loading any kernels.
summarize_joint_models <- function(weighted, output_directory) {
  stopifnot(all(c("deletion", "model", "component", "mean", "half", "weight") %in% names(weighted)),
            !anyDuplicated(weighted[, .(deletion, model, component)]),
            all(is.finite(weighted$mean)), all(is.finite(weighted$half)))
  coverage <- weighted[, .(complete = identical(sort(as.integer(deletion)), 0:50)),
                       by = .(model, component)]
  stopifnot(nrow(coverage) == 18L, all(coverage$complete),
            all(weighted[, .(weights = data.table::uniqueN(weight)), by = deletion]$weights == 1L))
  jackknife_se <- function(values) {
    stopifnot(length(values) == 50L, all(is.finite(values)))
    sqrt(49/50 * sum((values - mean(values))^2))
  }

  # 1. Report each component's weighted mean and participant-jackknife SE.
  summary <- weighted[, .(
    mean_liability = mean[deletion == 0],
    jackknife_se = jackknife_se(mean[deletion != 0]),
    half_probe_jackknife_se = jackknife_se(half[deletion != 0])
  ), by = .(model, component)]

  # 2. Retention compares weighted means, not disease-specific ratios.
  # Pair each model's component with that modality's single-model estimate
  # within the SAME deletion, preserving covariance in the retention SE.
  marginal <- weighted[model == component, .(deletion, component, marginal = mean)]
  ratios <- merge(weighted, marginal, by = c("deletion", "component"))
  stopifnot(nrow(ratios) == nrow(weighted))
  ratios[, retention := mean / marginal]
  retention <- ratios[, .(retention = retention[deletion == 0],
                           retention_se = jackknife_se(retention[deletion != 0])),
                      by = .(model, component)]
  summary <- merge(summary, retention, by = c("model", "component"))

  # 3. Sum the five full-model components inside each shared deletion.
  # Their SEs cannot be added or combined as if the components were independent.
  full <- weighted[model == "full"]
  stopifnot(all(full[, .N, by = deletion]$N == 5L))
  total <- full[, .(total = sum(mean)), by = deletion]
  total_summary <- total[, .(estimate = total[deletion == 0],
                             jackknife_se = jackknife_se(total[deletion != 0]))]
  dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(summary, file.path(output_directory, "summary_with_jackknife_se.tsv"), sep = "\t")
  data.table::fwrite(total_summary, file.path(output_directory, "full_model_total.tsv"), sep = "\t")
  data.table::fwrite(total, file.path(output_directory, "full_model_total_deletions.tsv"), sep = "\t")
  invisible(summary)
}
