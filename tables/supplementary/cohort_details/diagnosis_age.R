#!/usr/bin/env Rscript
# Rebuild cohort and covariate summaries from licensed prepared SourceData.
source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT"), "shared/section_paths.R"))
pd_require_compute()
source(pd_code_file("tables/supplementary/cohort_details/summarize.R"))
fo <- as.data.table(readRDS(cfg$RAW_FIRST_OCCURRENCE_RDS))
if (!"eid" %in% names(fo)) setnames(fo, 1, "eid")
fo[, eid := as.character(eid)]
stopifnot(!anyDuplicated(fo$eid))
idx <- match(fields$eid, fo$eid)
stopifnot(!anyNA(idx))
base <- as.IDate(fields$BASELINE_PROTEIN_DATE)
D <- matrix(NA_real_, nrow(fields), length(codes), dimnames = list(NULL, codes))
for (code in codes) {
  cols <- grep("^fo_date_", names(fo), value = TRUE)
  clean <- sub("^([A-Z][0-9]{2}).*$", "\\1", gsub("[^A-Za-z0-9]", "", toupper(sub("^fo_date_",
    "", cols))))
  cols <- cols[clean == code]
  stopifnot(length(cols) > 0)
  dates <- lapply(cols, function(v) as.numeric(as.IDate(fo[[v]][idx])))
  days <- do.call(pmin, c(dates, list(na.rm = TRUE))) - as.numeric(base)
  D[, code] <- days
  for (j in 1:3) {
    sel <- W[[j]][, code] == 1
    stopifnot(all(is.finite(days[sel])))
    if (j == 1)
      stopifnot(all(days[sel] > 0 & days[sel] <= 5 * 365.25))
    if (j == 2)
      stopifnot(all(days[sel] > 5 * 365.25 & days[sel] <= 10 * 365.25))
    if (j == 3)
      stopifnot(all(days[sel] > 0 & days[sel] <= 10 * 365.25))
  }
}
res <- list()
put <- function(x, scope, code, iv) {
  stopifnot(all(is.finite(x)))
  res[[length(res) + 1L]] <<- data.table(scope = scope, code = code, interval = iv, covariate = "AGE_AT_DIAGNOSIS",
    N = length(x), mean = mean(x), SD = sd(x), min = min(x), max = max(x))
}
for (iv in intervals) {
  w <- W[[iv]]
  mat <- D
  mat[w == 0] <- NA_real_
  sel <- rowSums(w) > 0
  first <- apply(mat[sel, , drop = FALSE], 1, min, na.rm = TRUE)
  put(fields$AGE[sel] + first/365.25, "Unique participants with any incident disease", "ALL",
    iv)
  event <- which(w == 1, arr.ind = TRUE)
  put(fields$AGE[event[, 1]] + D[event]/365.25, "Pooled participant-disease events", "ALL", iv)
  for (code in codes) {
    s <- w[, code] == 1
    put(fields$AGE[s] + D[s, code]/365.25, "Disease-specific", code, iv)
  }
}
fwrite(rbindlist(res), file.path(root, "diagnosis_age_summary.tsv"), sep = "\t")
print(rbindlist(res)[code == "ALL"])
