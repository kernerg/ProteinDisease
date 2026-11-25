#!/usr/bin/env Rscript
# Ordered medication/protein sensitivity; same calibration and full-panel denominator as the
# archived analysis.  All outputs go to the configured results root. Paired SEs use the same50
# deletions.
source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT"), "shared/section_paths.R"))

pd_require_compute()

source(pd_code_file("shared/legacy/workflow/secondary/medication_adjustment/common.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

D <- file.path(O, "ordered_leading_protein")

files <- unlist(lapply(0:50, function(b) unlist(lapply(c("E11", "N18", "I10"), function(cd) file.path(D,
  sprintf("%02d_%s_%s.tsv", b, cd, c("protein_only", "medication_first", "all_medications_first")))))))

stopifnot(all(file.exists(files)))

d <- rbindlist(lapply(files, fread))

stopifnot(nrow(d) == 459, all(d$fit_ok))

se <- function(x) {
  stopifnot(length(x) == 50, all(is.finite(x)))
  sqrt(49/50 * sum((x - mean(x))^2))
}

s <- d[, {
  out <- list()
  for (v in c("leading_protein_liability", "remaining_protein_liability", "medication_liability",
    "calibrated_sum_without_residual")) {
    x <- get(v)
    out[[v]] <- x[replicate == 0]
    out[[paste0(v, "_SE")]] <- se(x[replicate > 0])
  }
  out
}, by = .(code, protein, medication, model)]

pd <- merge(d[model == "protein_only"], d[model != "protein_only"], by = c("replicate", "code",
  "protein", "medication"), suffixes = c("_before", "_after"))

tests <- rbindlist(lapply(c("leading_protein_liability", "remaining_protein_liability"), function(v) {
  pd[, .(replicate, code, protein, comparison = model_after, component = v, difference = get(paste0(v,
    "_after")) - get(paste0(v, "_before")))]
}))

ts <- tests[, .(difference = difference[replicate == 0], SE = se(difference[replicate > 0])), by = .(code,
  protein, comparison, component)]

ts[, `:=`(P, 2 * pnorm(-abs(difference/SE)))]

fwrite(s, file.path(O, "ordered_leading_protein_summary.tsv"), sep = "\t")

fwrite(d, file.path(O, "ordered_leading_protein_replicates.tsv"), sep = "\t")

fwrite(ts, file.path(O, "ordered_leading_protein_paired_tests.tsv"), sep = "\t")

export <- pd_result_file("03_localization/secondary/medication_effects")

dir.create(export, recursive = TRUE, showWarnings = FALSE)

fwrite(s[model %in% c("protein_only", "medication_first")], file.path(export, "individual_drug_sensitivity.tsv"),
  sep = "\t")

