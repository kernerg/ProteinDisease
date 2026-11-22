#!/usr/bin/env Rscript
# Compare early and late prediction using saved participant-deletion results.
# This collector does not train predictors or fit variance-component models.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Usage: Rscript collect.R [/path/to/results]")
if (length(args)) setwd(normalizePath(args[1], mustWork = TRUE))
root <- "06_temporal/secondary/interval_prediction"
codes <- readLines(file.path(root, "codes.txt"))
stopifnot(length(codes) > 1L, !anyDuplicated(codes))
paths <- file.path(root, "jackknife", paste0(codes, ".tsv"))
if (!all(file.exists(paths))) stop("Missing disease-level temporal prediction evaluations")
evaluations <- rbindlist(lapply(paths, fread))

# 1. Require the same diseases, two predictors and 50 shared deletions.
# Replicate zero is the full sample. Interval PDVs are from the full-sample
# temporal fits, not from the fold-specific localization denominators.
required <- c("code", "replicate", "method", "weight", "PDV_early", "PDV_late", "R2_early", "R2_late")
numeric_columns <- setdiff(required, c("code", "method"))
stopifnot(all(required %in% names(evaluations)),
          setequal(evaluations$code, codes), setequal(evaluations$method, c("BLUP", "hybrid")),
          !anyDuplicated(evaluations[, .(code, replicate, method)]),
          all(is.finite(as.matrix(evaluations[, ..numeric_columns]))),
          all(evaluations$weight > 0))
coverage <- evaluations[, .(complete = identical(sort(as.integer(replicate)), 0:50)), by = .(code, method)]
stopifnot(nrow(coverage) == length(codes) * 2L, all(coverage$complete))
alignment <- evaluations[, .(weights = uniqueN(weight), early = uniqueN(PDV_early),
                              late = uniqueN(PDV_late)), by = .(code, replicate)]
stopifnot(all(alignment$weights == 1L), all(alignment$early == 1L), all(alignment$late == 1L))

# 2. Define the reported estimands once, for the full sample and every deletion.
# Recovery and relative change are ratios of weighted means on common diseases.
weighted_mean <- function(values, weights) sum(values * weights) / sum(weights)
interval_metrics <- function(data) {
  early_accuracy <- weighted_mean(data$R2_early, data$weight)
  late_accuracy <- weighted_mean(data$R2_late, data$weight)
  early_pdv <- weighted_mean(data$PDV_early, data$weight)
  late_pdv <- weighted_mean(data$PDV_late, data$weight)
  c(R2_early = early_accuracy, R2_late = late_accuracy,
    early_minus_late = early_accuracy - late_accuracy,
    relative_decrease = 1 - late_accuracy / early_accuracy,
    PDV_early = early_pdv, PDV_late = late_pdv,
    PDV_late_minus_early = late_pdv - early_pdv,
    recovery_early = early_accuracy / early_pdv,
    recovery_late = late_accuracy / late_pdv)
}
participant_summaries <- list()
disease_summaries <- list()
recovery_groups <- list()
for (predictor in c("BLUP", "hybrid")) {
  data <- evaluations[method == predictor]
  full <- data[replicate == 0]
  point <- interval_metrics(full)

  # 3. Participant jackknife: recompute weighted estimands within each deletion.
  # Pairing early and late estimates retains covariance in their difference.
  participant_deletions <- sapply(1:50, function(deletion) {
    interval_metrics(data[replicate == deletion])
  })
  participant_se <- sqrt(49 / 50 * rowSums(
    (participant_deletions - rowMeans(participant_deletions))^2
  ))
  participant_summaries[[predictor]] <- data.table(
    method = predictor, estimand = names(point), estimate = point,
    se = participant_se, p = 2 * pnorm(-abs(point / participant_se)),
    uncertainty = "conditional shared participant jackknife; scores fixed"
  )

  # 4. Disease jackknife is a separate heterogeneity analysis. Delete one
  # disease at a time, recompute weights and ratios, and use a t reference.
  disease_deletions <- sapply(codes, function(deleted_code) {
    interval_metrics(full[code != deleted_code])
  })
  disease_se <- sqrt((length(codes) - 1) / length(codes) * rowSums(
    (disease_deletions - rowMeans(disease_deletions))^2
  ))
  disease_summaries[[predictor]] <- data.table(
    method = predictor, estimand = names(point), estimate = point,
    se = disease_se, p = 2 * pt(-abs(point / disease_se), df = length(codes) - 1)
  )

  # 5. Describe recovery in diseases with larger early or late PDV. These
  # groups use full-sample estimates and are descriptive, not causal strata.
  # The alternative weighting is labeled explicitly as a sensitivity analysis.
  for (group in c("early_greater", "late_greater")) {
    selected <- if (group == "early_greater") full$PDV_early > full$PDV_late else full$PDV_early < full$PDV_late
    subset <- full[selected]
    for (sensitivity in c(FALSE, TRUE)) {
      weights <- subset$weight
      if (sensitivity) weights <- weights * abs(subset$PDV_early - subset$PDV_late)
      early_accuracy <- weighted_mean(subset$R2_early, weights)
      late_accuracy <- weighted_mean(subset$R2_late, weights)
      early_pdv <- weighted_mean(subset$PDV_early, weights)
      late_pdv <- weighted_mean(subset$PDV_late, weights)
      recovery_groups[[length(recovery_groups) + 1L]] <- data.table(
        method = predictor, group = group, n = nrow(subset),
        weighting = if (sensitivity) "sensitivity: incident counts times absolute PDV difference" else "incident counts",
        recovery = (early_accuracy + late_accuracy) / (early_pdv + late_pdv),
        recovery_early = early_accuracy / early_pdv,
        recovery_late = late_accuracy / late_pdv
      )
    }
  }
}

# 6. Save full-precision numerical sources shared by the table and figure.
summary <- rbindlist(participant_summaries)
fwrite(evaluations, file.path(root, "disease_deletions.tsv"), sep = "\t")
fwrite(summary, file.path(root, "weighted_summary.tsv"), sep = "\t")
fwrite(rbindlist(disease_summaries), file.path(root, "disease_jackknife.tsv"), sep = "\t")
fwrite(rbindlist(recovery_groups), file.path(root, "recovery_groups.tsv"), sep = "\t")
writeLines(c(
  "Conditional protein-only prediction uses covariate-aware interval liability calibration.",
  "Both intervals use the same diseases and 0–10-year incident-case weights within each deletion.",
  "PDV denominators are full-sample temporal estimates, not held-out-fold localization PDVs.",
  "Relative change and recovery are ratios of matched weighted means, recalculated in every deletion.",
  "Participant and disease jackknife uncertainties address different questions and remain separate."
), file.path(root, "COLLECTION_PROVENANCE.txt"))

# 7. Show the two interval means and one participant-jackknife SE per bar.
plot_data <- summary[method == "hybrid"]
pdf(file.path(root, "SuppFig_temporal_prediction.pdf"), width = 8, height = 4)
par(mfrow = c(1, 2), mar = c(4, 4, 1, 1))
for (measure in c("R2", "PDV")) {
  values <- plot_data[match(paste0(measure, c("_early", "_late")), estimand)]
  locations <- barplot(100 * values$estimate, names.arg = c("0–5 years", "5–10 years"),
                      col = c("#604090", "#3c7f8b"),
                      ylim = c(0, max(100 * (values$estimate + values$se)) * 1.15),
                      ylab = paste0(if (measure == "R2") "Prediction R²" else "Full-sample PDV", " (%)"))
  arrows(locations, 100 * (values$estimate - values$se), locations,
         100 * (values$estimate + values$se), angle = 90, code = 3, length = .05)
}
dev.off()
cat("Collected", length(codes), "diseases, both predictors and all 50 shared deletions.\n")
