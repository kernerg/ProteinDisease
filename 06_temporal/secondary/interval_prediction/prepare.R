#!/usr/bin/env Rscript
# Use the same disease set as the corrected temporal-correlation analysis.
# Selection here requires a finite corrected estimate, not significance.
library(data.table)
root <- "06_temporal/secondary/interval_prediction"
summary <- fread("06_temporal/primary/interval_components/disease_summary.tsv")
stopifnot(nrow(summary) == 125L, !anyDuplicated(summary$code),
          all(c("rP_status", "rP") %in% names(summary)))
codes <- sort(summary[rP_status == "passed" & is.finite(rP), code])
stopifnot(length(codes) > 1L)
dir.create(root, recursive = TRUE, showWarnings = FALSE)
path <- file.path(root, "codes.txt")
if (file.exists(path) && !identical(readLines(path), codes)) {
  stop("Existing temporal prediction disease set differs; review before reusing its fits")
}
writeLines(codes, path)
cat("Prepared", length(codes), "diseases with corrected temporal correlations.\n")
