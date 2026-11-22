#!/usr/bin/env Rscript
# Build the cohort, disease-count and covariate-distribution parts of
# Supplementary Table 1 from the same aligned bundle used by the analyses.
# No participant-level rows are written to the numerical table outputs.

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript describe_cohort.R /path/to/results disease_labels.tsv\n",
       "The disease-label file must have columns code and disease.")
}
results_root <- normalizePath(args[1], mustWork = TRUE)
labels_path <- normalizePath(args[2], mustWork = TRUE)
bundle_path <- file.path(results_root, "shared/intermediates/analysis_bundle.rds")
if (!file.exists(bundle_path)) stop("Prepare the aligned analysis bundle first: ", bundle_path)

# 1. Read outcomes, baseline covariates, and the frozen disease names.
# The bundle already aligns every matrix to the same participant ordering.
analysis <- readRDS(bundle_path)
labels <- fread(labels_path, colClasses = "character")
stopifnot(all(c("code", "disease") %in% names(labels)),
          !anyDuplicated(labels$code), setequal(labels$code, analysis$codes),
          !anyNA(labels$disease), all(nzchar(labels$disease)),
          length(analysis$codes) == 125L, !anyDuplicated(analysis$eid),
          nrow(analysis$C) == length(analysis$eid),
          all(is.finite(analysis$C)))
N <- length(analysis$eid)
output <- file.path(results_root, "tables/supplementary/table1/numerical")
dir.create(output, recursive = TRUE, showWarnings = FALSE)
write_result <- function(table, name) fwrite(table, file.path(output, name), sep = "\t")

# 2. Define disjoint early and late incident cases from cumulative statuses.
# Baseline includes the study's 183-day washout, as defined upstream.
# Full incidence is the union of early and late cases, not their overlap.
cases_by_disease <- lapply(analysis$codes, function(code) {
  outcomes <- analysis$Y[[code]]
  stopifnot(is.matrix(outcomes), nrow(outcomes) == N, ncol(outcomes) == 3L,
            all(outcomes %in% 0:1), all(outcomes[, 1] <= outcomes[, 2]),
            all(outcomes[, 2] <= outcomes[, 3]))
  list(baseline = outcomes[, 1] == 1,
       early = outcomes[, 2] - outcomes[, 1] == 1,
       late = outcomes[, 3] - outcomes[, 2] == 1,
       full = outcomes[, 3] - outcomes[, 1] == 1)
})
names(cases_by_disease) <- analysis$codes
counts <- rbindlist(lapply(analysis$codes, function(code) {
  cases <- cases_by_disease[[code]]
  prevalent <- sum(cases$baseline)
  early <- sum(cases$early)
  late <- sum(cases$late)
  data.table(code = code, N = N, baseline_cases = prevalent,
             early_incident_cases = early, late_incident_cases = late,
             full_incident_cases = early + late,
             baseline_prevalence = prevalent / N,
             early_case_fraction = early / N,
             late_case_fraction = late / N,
             full_case_fraction = (early + late) / N,
             early_risk_set = N - prevalent,
             late_risk_set = N - prevalent - early,
             full_risk_set = N - prevalent)
}))
counts <- merge(labels[, .(code, disease)], counts, by = "code")
stopifnot(nrow(counts) == 125L,
          all(counts$early_incident_cases + counts$late_incident_cases == counts$full_incident_cases))
write_result(counts, "disease_counts.tsv")

# 3. Count people with any studied disease once per interval. A person with
# two diseases contributes once here, but twice to disease-event totals.
unique_cases <- lapply(c("early", "late", "full"), function(interval) {
  Reduce(`|`, lapply(cases_by_disease, `[[`, interval))
})
names(unique_cases) <- c("early", "late", "full")
cohort <- rbindlist(lapply(names(unique_cases), function(interval) {
  data.table(interval = interval, cohort_participants = N,
             unique_incident_participants = sum(unique_cases[[interval]]),
             incident_disease_events = sum(vapply(cases_by_disease,
               function(cases) sum(cases[[interval]]), numeric(1))))
}))
write_result(cohort, "cohort_counts.tsv")

# 4. Describe baseline covariates among incident cases. Keep the actual design
# column names: binary dummy means are category proportions; continuous means
# and SDs are in their original analysis units. Exclude the constant intercept.
covariates <- analysis$C
stopifnot("AGE" %in% colnames(covariates))
if (!"AGE2" %in% colnames(covariates)) {
  covariates <- cbind(covariates, AGE2 = (covariates[, "AGE"] - mean(covariates[, "AGE"]))^2)
}
constant <- apply(covariates, 2, function(values) length(unique(values)) == 1L)
covariates <- covariates[, !constant, drop = FALSE]
is_indicator <- apply(covariates, 2, function(values) all(values %in% 0:1))
describe <- function(selected, code, interval, scope) {
  values <- covariates[selected, , drop = FALSE]
  data.table(scope = scope, code = code, interval = interval,
             covariate = colnames(values), type = ifelse(is_indicator, "Indicator", "Quantitative"),
             N = nrow(values),
             mean = if (nrow(values)) colMeans(values) else NA_real_,
             SD = if (nrow(values) > 1L) apply(values, 2, sd) else NA_real_)
}
descriptions <- lapply(names(unique_cases), function(interval) {
  describe(unique_cases[[interval]], "ALL", interval, "Unique participants")
})
for (code in analysis$codes) {
  for (interval in names(unique_cases)) {
    descriptions[[length(descriptions) + 1L]] <- describe(
      cases_by_disease[[code]][[interval]], code, interval, "Disease-specific cases"
    )
  }
}
write_result(rbindlist(descriptions), "baseline_covariate_distributions.tsv")

# 5. Record what this table covers. Medication screening, raw-field coding and
# participant exclusion counts require their own upstream producer outputs;
# they cannot be inferred from an already filtered analysis bundle.
provenance <- data.table(input = c("Aligned analysis bundle", "Disease labels"),
                         path = c(bundle_path, labels_path),
                         md5 = unname(tools::md5sum(c(bundle_path, labels_path))))
write_result(provenance, "input_provenance.tsv")
writeLines(c(
  "Supplementary Table 1. Participants, diseases, covariates and medication selection",
  "This stage creates disease counts and baseline covariate summaries only.",
  "early = 0–5 years; late = 5–10 years; full = 0–10 years, following baseline washout.",
  "Case fractions use the full cohort denominator; risk-set sizes are reported separately.",
  "ALL counts each participant once per interval; disease-event totals can count a person more than once.",
  "AGE2 is centered on the full analysis cohort. Binary indicator means are proportions.",
  "Medication selection, assay/input dictionaries and exclusion-flow sheets remain separate inputs."
), file.path(output, "README.txt"))
cat("Saved disease counts, cohort counts and covariate summaries for", length(analysis$codes), "diseases.\n")
