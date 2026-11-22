#!/usr/bin/env Rscript
# Supplementary Figures 13 and 14: saved prediction sensitivities.
# No models are fitted here. The numerical collectors retain full precision,
# report their calibration, and use shared participant resamples.
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L || !args[1] %in% c("medication-free", "training-size")) {
  stop("Usage: prediction_sensitivities.R medication-free|training-size RESULTS OUTPUT.pdf")
}
analysis <- args[1]
results <- normalizePath(args[2])
output <- args[3]
dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)

if (analysis == "medication-free") {
  # The archived sensitivity omits age squared as well as medication terms.
  # Include that design difference directly on the figure.
  data <- fread(file.path(results,
    "04_prediction/secondary/no_targeted_medication/weighted_summary.tsv"))
  methods <- c("baseline", "baseline_sparse", "baseline_HYBRID")
  stopifnot(setequal(data$method, methods), all(is.finite(data$SE)))
  data[, predictor := factor(method, levels = methods,
    labels = c("Clinical", "Clinical + CZ", "Clinical + BLUP+FE"))]
  plot <- ggplot(data, aes(predictor, estimate)) +
    geom_point(size = 3, color = "#604087") +
    geom_errorbar(aes(ymin = estimate - SE, ymax = estimate + SE), width = .15) +
    labs(x = NULL, y = "Total-liability prediction R²",
      subtitle = "26 matched diseases; archived baseline omits medication indicators and age²")
} else {
  # Only complete disease-matched training sizes are plotted. Incomplete 25%
  # fits must not be averaged with the 26-disease estimates at larger sizes.
  directory <- file.path(results, "04_prediction/secondary/training_size")
  full <- file.path(directory, "COMPLETE")
  if (!file.exists(full)) directory <- file.path(directory, "complete_sizes_review")
  data <- fread(file.path(directory, "weighted_summary.tsv"))
  stopifnot(all(is.finite(data$estimate)), all(is.finite(data$SE)))
  data[, predictor := factor(method,
    levels = c("baseline", "baseline_sparse", "baseline_HYBRID"),
    labels = c("Clinical", "Clinical + CZ", "Clinical + BLUP+FE"))]
  plot <- ggplot(data, aes(fraction, estimate, color = predictor, shape = predictor)) +
    geom_line() + geom_point(size = 2.5) +
    geom_errorbar(aes(ymin = estimate - SE, ymax = estimate + SE), width = .02) +
    scale_x_continuous(breaks = sort(unique(data$fraction)), labels = label_percent()) +
    scale_color_manual(values = c("grey50", "#278A8A", "#604087")) +
    labs(x = "Fraction of original training sample", y = "Total-liability prediction R²",
      color = NULL, shape = NULL,
      subtitle = if (file.exists(full)) "26 matched diseases; same held-out participants" else
        "26 matched diseases at complete sizes; incomplete 25% analysis omitted")
}
plot <- plot + scale_y_continuous(labels = label_percent()) +
  theme_classic(base_size = 12) + theme(legend.position = "top")
ggsave(output, plot, width = 9, height = 4.5)
fwrite(data, sub("[.]pdf$", "_source.tsv", output), sep = "\t")
