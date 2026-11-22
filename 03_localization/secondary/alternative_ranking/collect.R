#!/usr/bin/env Rscript
# Paired global-elastic-net versus BLUP localization on the common disease set.
# Shared fold bootstrap keeps rankings, held-out fits and positive calibration
# denominators fixed, matching the primary P50 uncertainty convention.
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
results <- normalizePath(args[1])
source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT"), "03_localization/primary/localization_curve.R"))
directory <- file.path(results, "03_localization/secondary/alternative_ranking")
codes <- readLines(file.path(results, "fold_jobs/codes.txt"))
completed <- codes[file.exists(file.path(directory, "fits", codes, "COMPLETE"))]
if (!length(completed)) stop("No completed alternative rankings.")
# Require valid held-out fits in BOTH methods. Do not silently use failed
# primary-reference fits merely to complete the secondary comparison.
primary_qc <- rbindlist(lapply(completed, function(code) {
  z <- fread(file.path(results, "03_localization/primary/disease_fits", code,
                       "localization_fold_results.tsv"))
  data.table(code=code, invalid_primary_rows=sum(!(z$fit_ok %in% TRUE) | !is.finite(z$Vp_topK_obs)))
}))
fwrite(primary_qc,file.path(directory,"primary_fit_quality.tsv"),sep="\t")
excluded <- primary_qc[invalid_primary_rows>0,code]
completed <- setdiff(completed,excluded)
if (!length(completed)) stop("No matched diseases pass both methods' fit checks.")
# Distinguish a method-domain exclusion from an unfinished computation.
# A REML-fixed ridge penalty is undefined when training Vp or Ve is <=0.
# Do not replace these estimates with a positive floor or arbitrary penalty.
status <- rbindlist(lapply(codes, function(code) {
  path <- file.path(directory, "fits", code)
  covariance_files <- list.files(path, pattern = "^training_covariance_fold[1-5][.]rds$", full.names = TRUE)
  invalid <- vapply(covariance_files, function(file) {
    x <- readRDS(file)
    !is.finite(x$Vp) || !is.finite(x$Ve) || x$Vp <= 0 || x$Ve <= 0
  }, logical(1))
  data.table(code = code, complete = code %in% completed,
    eligibility = if (code %in% completed) "Eligible and completed" else
      if (code %in% excluded) "Excluded: invalid primary heldout fit" else
      if (any(invalid)) "Ineligible: nonpositive training variance" else "Unfinished or numerical failure")
}))
fwrite(status, file.path(directory, "completion.tsv"), sep = "\t")
set.seed(20261011)
draws <- replicate(1000L, sample(1:5, 5, replace = TRUE))
# Reuse identical fold multiplicities; retain all1000 shared resamples.
signatures <- apply(draws,2,function(x)paste(tabulate(x,nbins=5),collapse=","))
unique_draws <- which(!duplicated(signatures))
lookup <- match(signatures,signatures[unique_draws])
measure <- function(z) {
  curve <- make_weighted_localization_curve(z, 2923L)
  j <- which(curve$isotonic_ratio >= .5)[1]
  i <- j - 1L
  P50 <- if (j == 1L) curve$K[j] else curve$K[i] +
    (.5 - curve$isotonic_ratio[i]) / (curve$isotonic_ratio[j] - curve$isotonic_ratio[i]) * (curve$K[j] - curve$K[i])
  AUC <- sum(diff(curve$K / 2923L) *
    (head(curve$isotonic_ratio, -1) + tail(curve$isotonic_ratio, -1)) / 2)
  c(P50 = P50, recovery_curve_AUC = AUC)
}
rows <- list()
for (code in completed) {
  for (method in c("BLUP", "global_enet")) {
    path <- if (method == "BLUP") file.path(results, "03_localization/primary/disease_fits", code) else
      file.path(directory, "fits", code)
    z <- fread(file.path(path, "localization_fold_results.tsv"))
    stopifnot(setequal(z$fold, 1:5), all(z$fit_ok))
    cal <- mean(unique(z[, .(fold, Vp_full_heldout_obs)])$Vp_full_heldout_obs)
    z[, localization_ratio_calibrated := Vp_topK_obs / cal]
    evaluate <- function(folds, replicate) {
      selected <- rbindlist(lapply(folds, function(f) z[fold == f]))
      m <- measure(selected)
      data.table(code = code, method = method, replicate = replicate,
                 metric = names(m), value = as.numeric(m))
    }
    unique_results <- rbindlist(lapply(seq_along(unique_draws),function(i)
      evaluate(draws[,unique_draws[i]],i)))
    expanded <- rbindlist(lapply(1:1000,function(b) {
      z <- copy(unique_results[replicate==lookup[b]])
      z[,replicate:=b]
      z
    }))
    rows[[length(rows)+1L]] <- rbind(evaluate(1:5,0L),expanded)
  }
}
all <- rbindlist(rows)
weights <- fread(file.path(results, "03_localization/primary/summary/disease_summary.tsv"))[, .(code, n_incident)]
all <- merge(all, weights, by = "code")
summary <- all[, .(estimate = value[replicate == 0L], SE = sd(value[replicate > 0L])),
               by = .(code, method, metric)]
weighted <- all[, .(value = weighted.mean(value, n_incident)), by = .(replicate, method, metric)]
wide <- dcast(weighted, replicate + metric ~ method, value.var = "value")
wide[, difference := global_enet - BLUP]
contrasts <- wide[, .(difference = difference[replicate == 0L], SE = sd(difference[replicate > 0L])), by = metric]
contrasts[, p := 2 * pnorm(-abs(difference / SE))]
fwrite(summary, file.path(directory, "disease_summary.tsv"), sep = "\t")
fwrite(contrasts, file.path(directory, "weighted_comparisons.tsv"), sep = "\t")
fwrite(all, file.path(directory, "replicates.tsv.gz"), sep = "\t")
points <- dcast(summary, code + metric ~ method, value.var = "estimate")
plot <- ggplot(points, aes(BLUP, global_enet)) + geom_abline(slope = 1, intercept = 0, linetype = 2) +
  geom_point(color = "#673E97") + facet_wrap(~metric, scales = "free") +
  labs(x = "BLUP ranking", y = "Global elastic-net ranking",
       subtitle = paste(length(completed), "matched diseases; conditional shared-fold bootstrap")) +
  theme_classic(base_size = 12)
figures <- file.path(results, "figures/supplementary")
dir.create(figures, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(figures, "SuppFig09_alternative_rankings.pdf"), plot, width = 9, height = 4.3)
writeLines(if (length(completed) == 125L) "Complete" else "Partial common-disease comparison; see completion.tsv",
           file.path(directory, "COLLECTION_STATUS.txt"))

if (all(status$complete | grepl("^(Ineligible|Excluded)", status$eligibility))) {
  writeLines(paste(length(completed), "eligible matched diseases;", sum(!status$complete),
                   "ineligible diseases explicitly listed in completion.tsv"),
             file.path(directory, "COMPLETE"))
}
