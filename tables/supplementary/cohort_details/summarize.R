#!/usr/bin/env Rscript
# Rebuild cohort and covariate summaries from licensed prepared SourceData.
source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT"), "shared/section_paths.R"))
pd_require_compute()
suppressPackageStartupMessages(library(data.table))
root <- pd_result_file("tables/supplementary/cohort_details")
dir.create(root, recursive = TRUE, showWarnings = FALSE)
e <- new.env(parent = baseenv())
sys.source(pd_code_file("shared/legacy/config.R"), e)
cfg <- as.list(e)
file.copy(pd_code_file("tables/supplementary/cohort_details/disease_labels.tsv"), file.path(root,
  "codes.tsv"), overwrite = TRUE)
source(file.path(cfg$PACKAGE_ROOT, "core/definitions/fixed_effects.R"))
fields <- fread(file.path(cfg$INPUT_BUILD_ROOT, "03_paper_cohort/paper_cohort_source_fields.tsv.gz"),
  colClasses = list(character = "eid"))
paper <- readRDS(file.path(cfg$INPUT_BUILD_ROOT, "03_paper_cohort/paper_cohort_fixed_effects.rds"))
fields <- fields[match(as.character(paper$eid), eid)]
stopifnot(identical(as.character(fields$eid), as.character(paper$eid)))
cache <- file.path(cfg$INTERMEDIATE_DATA_ROOT, "pdv/bivariate_unbounded_lowrank_reml_group_jackknife/50groups_seed20261007")
cal <- readRDS(file.path(cache, "calibration_v2/inputs.rds"))
stopifnot(nrow(fields) == cal$N)
if (!is.null(cal$eid)) stopifnot(identical(as.character(cal$eid), as.character(fields$eid)))
codes <- fread(file.path(root, "codes.tsv"))$code
stopifnot(length(codes) == 125L, all(codes %in% names(cal$Y)))
intervals <- c("0-5 years", "5-10 years", "0-10 years")
W <- setNames(lapply(intervals, function(iv) matrix(0L, nrow(fields), 125, dimnames = list(NULL,
  codes))), intervals)
for (k in seq_along(codes)) {
  y <- cal$Y[[codes[k]]]
  W[[1]][, k] <- y[, "C5"] - y[, "C0"]
  W[[2]][, k] <- y[, "C10"] - y[, "C5"]
  W[[3]][, k] <- y[, "C10"] - y[, "C0"]
}
stopifnot(all(W[[1]] + W[[2]] == W[[3]]))
cont <- CANONICAL_QUANTITATIVE_COVARIATES
cats <- CANONICAL_CATEGORICAL_COVARIATES
quant <- list()
categorical <- list()
counts <- list()
summarize <- function(w, scope, code, interval) {
  n <- sum(w)
  if (n == 0)
    return(invisible(NULL))
  counts[[length(counts) + 1L]] <<- data.table(scope = scope, code = code, interval = interval,
    N_observations = n, N_unique_participants = sum(w > 0))
  for (v in cont) {
    x <- as.numeric(fields[[v]])
    good <- is.finite(x) & w > 0
    nobs <- sum(w[good])
    mu <- sum(w[good] * x[good])/nobs
    sdv <- if (nobs > 1)
      sqrt(sum(w[good] * (x[good] - mu)^2)/(nobs - 1)) else NA_real_
    quant[[length(quant) + 1L]] <<- data.table(scope = scope, code = code, interval = interval,
      covariate = v, N = nobs, mean = mu, SD = sdv, min = min(x[good]), max = max(x[good]))
  }
  for (v in cats) {
    x <- as.character(fields[[v]])
    for (level in sort(unique(x))) {
      ct <- sum(w[x == level])
      p <- ct/n
      categorical[[length(categorical) + 1L]] <<- data.table(scope = scope, code = code, interval = interval,
        covariate = v, level = level, N = n, count = ct, percent = 100 * p, indicator_mean = p,
        indicator_SD = if (n > 1)
          sqrt(n/(n - 1) * p * (1 - p)) else NA_real_)
    }
  }
}
for (iv in intervals) {
  w <- W[[iv]]
  summarize(as.integer(rowSums(w) > 0), "Unique participants with any incident disease", "ALL",
    iv)
  summarize(rowSums(w), "Pooled participant-disease events", "ALL", iv)
  for (code in codes) summarize(w[, code], "Disease-specific", code, iv)
}
fwrite(rbindlist(quant), file.path(root, "quantitative_summary.tsv"), sep = "\t")
fwrite(rbindlist(categorical), file.path(root, "categorical_summary.tsv"), sep = "\t")
fwrite(rbindlist(counts), file.path(root, "case_counts.tsv"), sep = "\t")
fwrite(data.table(covariate = c(cont, cats), type = c(rep("quantitative", length(cont)), rep("categorical",
  length(cats)))), file.path(root, "covariates.tsv"), sep = "\t")
writeLines(c("All covariates are measured at original baseline; age is not advanced to diagnosis or interval start.",
  "Canonical N=31,082 participants; 125 disease panel.", "Unique-person summary counts each participant once per interval if they have any of the 125 incident diseases. The same person can appear in both windows for different diseases.",
  "Event-pooled summary repeats a participant once for each incident disease in that interval. Quantitative SD is the frequency-weighted sample SD (denominator number of events minus 1), not an SE.",
  "Disease-specific summaries count each incident case once per disease.", "Categorical levels are preserved from source data; coding labels must be verified before relabeling. Indicator means/SDs are supplied as well as counts/percentages.",
  "Intercept excluded because it is a constant rather than a participant characteristic."), file.path(root,
  "notes.txt"))
print(rbindlist(counts)[code == "ALL"])

# Derive prevalence and both matched-cohort case counts from the same outcomes.
cm <- readRDS(pd_source_file("intermediate/expanded_release/reference_inputs/metabolomics/common_geometry.rds"))
ids <- as.character(paper$eid)
match_rows <- match(as.character(cm$ids), ids)
stopifnot(!anyNA(match_rows))
baseline <- rbindlist(lapply(codes, function(code) {
  y <- cal$Y[[code]]
  data.table(code = code, N = nrow(y), n_prevalent = sum(y[, "C0"]), n_incident = sum(y[, "C10"] -
    y[, "C0"]), n_incident_0to10 = sum(y[, "C10"] - y[, "C0"]), n_incident_matched = sum(y[match_rows,
    "C10"] - y[match_rows, "C0"]))
}))
fwrite(baseline, file.path(root, "baseline_case_counts.tsv"), sep = "\t")
