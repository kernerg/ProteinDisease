#!/usr/bin/env Rscript
# Collect the five external-PRS comparisons from saved point estimates and
# shared participant bootstrap evaluations. Fitted scores are not retrained.
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
root <- "04_prediction/secondary/external_scores"
codes <- c("I10", "I20", "I50", "J44", "M10")
fit_directories <- file.path(root, "fits", codes)
stopifnot(all(file.exists(file.path(fit_directories, "MARGINAL_CLINICAL_COMPLETE"))))

# 1. Read every disease on the same set of shared bootstrap resamples.
# The worker uses conditional calibration for covariate-adjusted scores and
# marginal interval calibration for total clinical-inclusive predictions.
points <- rbindlist(lapply(fit_directories, function(directory) {
  fread(file.path(directory, "point_estimates.tsv"))
}))
bootstrap <- rbindlist(lapply(fit_directories, function(directory) {
  fread(file.path(directory, "bootstrap.tsv.gz"))
}))
stopifnot(setequal(points$code, codes), setequal(bootstrap$code, codes),
          !anyDuplicated(points[, .(code, method)]),
          !anyDuplicated(bootstrap[, .(code, method, replicate)]),
          all(is.finite(points$R2_liability)), all(is.finite(bootstrap$R2_liability)))
methods <- unique(points$method)
stopifnot(nrow(points) == length(codes) * length(methods),
          setequal(methods, bootstrap$method))
coverage <- bootstrap[, .(complete = identical(sort(as.integer(replicate)), 1:1000)),
                       by = .(code, method)]
stopifnot(nrow(coverage) == nrow(points), all(coverage$complete))

# 2. Form weighted means within each resample before calculating uncertainty.
# Every compared method must use the same incident-case weights.
weights <- bootstrap[, .(counts = uniqueN(n_incident)), by = .(code, replicate)]
point_weights <- points[, .(counts = uniqueN(n_incident)), by = code]
stopifnot(all(weights$counts == 1L), all(point_weights$counts == 1L))
weighted <- points[, .(estimate = weighted.mean(R2_liability, n_incident)), by = method]
weighted_bootstrap <- bootstrap[, .(estimate = weighted.mean(R2_liability, n_incident)),
                                by = .(replicate, method)]
uncertainty <- weighted_bootstrap[, .(se = sd(estimate),
                                      lower = quantile(estimate, .025),
                                      upper = quantile(estimate, .975)), by = method]
weighted <- merge(weighted, uncertainty, by = "method")
disease <- merge(points, bootstrap[, .(se = sd(R2_liability)), by = .(code, method)],
                 by = c("code", "method"))

# 3. Compare predictors in paired bootstrap samples. Relative gains use the
# ratio of weighted means, with the same diseases and weights on both sides.
point_wide <- dcast(weighted, . ~ method, value.var = "estimate")
resample_wide <- dcast(weighted_bootstrap, replicate ~ method, value.var = "estimate")
comparisons <- list(c("PRS_Hybrid", "PRS_Sparse"),
                    c("Clinical_PRS_Hybrid", "Clinical_PRS_Sparse"),
                    c("PRS_Hybrid", "Hybrid_PrRS"),
                    c("PRS_Sparse", "Sparse_PrRS"))
contrasts <- rbindlist(lapply(comparisons, function(methods) {
  target <- methods[1]
  reference <- methods[2]
  difference <- point_wide[[target]] - point_wide[[reference]]
  difference_se <- sd(resample_wide[[target]] - resample_wide[[reference]])
  data.table(target = target, reference = reference, difference = difference,
             se = difference_se, p = 2 * pnorm(-abs(difference / difference_se)),
             relative_gain = point_wide[[target]] / point_wide[[reference]] - 1,
             relative_gain_se = sd(resample_wide[[target]] / resample_wide[[reference]] - 1))
}))

# 4. Save full-precision numerical results for figures and supplementary tables.
# Separate clinical-inclusive exports make their different calibration explicit.
save_result <- function(table, name) fwrite(table, file.path(root, name), sep = "\t")
save_result(disease, "disease_results.tsv")
save_result(disease[method %in% c("PRS_Hybrid", "PRS_Sparse")], "residual_disease_results.tsv")
save_result(weighted, "weighted_summary.tsv")
save_result(weighted_bootstrap, "weighted_bootstrap.tsv.gz")
save_result(contrasts, "paired_weighted_contrasts.tsv")
save_result(disease[grepl("^Clinical", method)], "marginal_clinical_disease.tsv")
save_result(weighted[grepl("^Clinical", method)], "marginal_clinical_weighted.tsv")

# 5. Render the existing comparison using the shared plotting function.
source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT"), "figures/supplementary/supp11_plot.R"))
figure <- plot_prs_proteomic_comparison(disease)
ggsave(file.path(root, "SuppFig_PRS_PrRS_expanded.pdf"), figure, width = 8, height = 3.5)
bar <- ggplot(weighted, aes(method, estimate * 100)) +
  geom_col(fill = "#604090") +
  geom_errorbar(aes(ymin = 100 * (estimate - se), ymax = 100 * (estimate + se)), width = .2) +
  labs(x = NULL, y = "Weighted mean prediction R² (%)") + theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(root, "PRS_PrRS_weighted_means.pdf"), bar, width = 9, height = 4)
writeLines("All five diseases; shared conditional participant bootstrap; ratios of weighted means for relative gains.",
           file.path(root, "COMPLETE"))
