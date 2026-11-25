suppressPackageStartupMessages(library(data.table))
source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT"), "03_localization/primary/localization_curve.R"))
interp <- function(z, q = 0.5) {
  setorder(z, K)
  j <- which(z$isotonic_ratio >= q)[1]
  if (is.na(j))
    return(NA_real_)
  if (j == 1)
    return(z$K[1])
  i <- j - 1
  z$K[i] + (q - z$isotonic_ratio[i])/(z$isotonic_ratio[j] - z$isotonic_ratio[i]) * (z$K[j] - z$K[i])
}
full <- fread("02_pdv/primary/disease_summary.tsv")
weights <- rbindlist(lapply(full$code, function(code) fread(file.path("02_pdv/primary/disease_fits",
  paste0(code, "_00.tsv")))))[, .(code, n_incident)]
codes <- sort(full$code)
stopifnot(length(codes) == 125L)
root <- "03_localization/primary/summary"
dir.create(root, recursive = TRUE, showWarnings = FALSE)
cfg <- list(LOCALIZATION_BIVARIATE_UNBOUNDED_PRIMARY_ROOT = "03_localization/primary/disease_fits")
# Preserve the resampled-calibration sensitivity before producing fixed-calibration intervals.
old <- file.path(root, "resampled_calibration_sensitivity")
if (file.exists(file.path(root, "aggregate_summary.tsv")) && !dir.exists(old)) {
  dir.create(old)
  fs <- list.files(root, full.names = TRUE)
  fs <- fs[!dir.exists(fs)]
  file.copy(fs, old)
}
B <- 1000
set.seed(20261011)
draws <- replicate(B, sample(1:5, 5, TRUE))
signatures <- apply(draws, 2, function(v) paste(tabulate(v, nbins = 5), collapse = ","))
unique_b <- which(!duplicated(signatures))
lookup <- match(signatures, signatures[unique_b])
out <- list()
pts <- list()
for (code in codes) {
  base <- file.path(cfg$LOCALIZATION_BIVARIATE_UNBOUNDED_PRIMARY_ROOT, code)
  z <- fread(file.path(base, "localization_fold_results.tsv"))
  cv <- fread(file.path(base, "localization_curve.tsv"))
  stopifnot(setequal(z$fold, 1:5))
  pd <- data.table(PDV_liability = full$PDV[match(code, full$code)])

  # Shared fold draws preserve cross-disease dependence; frozen rankings/fits.
  rr <- lapply(unique_b, function(b) {
    dd <- draws[, b]
    t <- rbindlist(lapply(seq_along(dd), function(i) {
      v <- copy(z[fold == dd[i]])
      v[, fold_boot := i]
      v
    }))
    cal <- mean(unique(z[, .(fold, Vp_full_heldout_obs)])$Vp_full_heldout_obs)
    if (!is.finite(cal) || cal <= 0)
      return(data.table(replicate = b, P50 = NA_real_))
    t[, localization_ratio_calibrated := Vp_topK_obs/cal]
    data.table(replicate = b, P50 = interp(make_weighted_localization_curve(t, 2923)))
  })
  cached <- rbindlist(rr)
  out[[code]] <- cached[lookup][, `:=`(replicate = 1:B, code = code)]
  message("P50 uncertainty complete: ", code)
  # case weights obtained from current figure cohort table below
  pts[[code]] <- data.table(code = code, P50 = interp(cv), PDV = pd$PDV_liability)
}
D <- rbindlist(out)
T <- rbindlist(pts)
L <- weights
T <- merge(T, L[, .(code, n_incident)], by = "code")
S <- D[, .(P50_SE = sd(P50, na.rm = TRUE), P50_bootstrap_low = quantile(P50, 0.025, na.rm = TRUE),
  P50_bootstrap_high = quantile(P50, 0.975, na.rm = TRUE), n_valid = sum(is.finite(P50))), by = code]
S <- merge(T, S, by = "code")
W <- merge(D, T[, .(code, n_incident)], by = "code")[, .(mean = if (all(is.finite(P50))) weighted.mean(P50,
  n_incident) else NA_real_, median = if (all(is.finite(P50))) median(P50) else NA_real_), by = replicate]
fwrite(S, file.path(root, "disease_summary.tsv"), sep = "\t")
fwrite(D, file.path(root, "replicates.tsv.gz"), sep = "\t")
fwrite(W, file.path(root, "aggregate_replicates.tsv"), sep = "\t")
fwrite(data.table(metric = c("weighted_mean", "median"), estimate = c(weighted.mean(T$P50, T$n_incident),
  median(T$P50)), SE = c(sd(W$mean, na.rm = TRUE), sd(W$median, na.rm = TRUE)), n_valid = c(sum(is.finite(W$mean)),
  sum(is.finite(W$median)))), file.path(root, "aggregate_summary.tsv"), sep = "\t")
writeLines(c("Shared resampling of five held-out folds across diseases; 1000 draws.", "Conditional cross-fit fold-bootstrap uncertainty: frozen protein rankings, original positive full-proteome calibration denominator and fitted held-out variance components; overlapping training sets are not refitted.",
  "Intervals use interpolated isotonic crossings; not a participant jackknife or unconditional training uncertainty.",
  "Primary conditional intervals hold the original positive calibration fixed. The resampled-calibration sensitivity is retained separately, including undefined draws; calibration uncertainty is not included in the primary conditional intervals."),
  file.path(root, "provenance.txt"))
