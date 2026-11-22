#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

# ============================================================
# Check the disease-level source files before submitting jobs
# ============================================================
#
# This script does not fit anything.  It verifies that every disease in the
# requested manifest has the three source files needed by the fresh route:
#   1. integrated sample information;
#   2. direct 0-10y phenotype used by prediction;
#   3. direct 0-10y keep file used by prediction.
#
# Usage:
#   Rscript fresh_build/preflight_sources.R PACKAGE_ROOT [DISEASE_LIST] [LOG_DIR]

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L || length(args) > 3L) {
  stop(
    "Usage: Rscript fresh_build/preflight_sources.R ",
    "PACKAGE_ROOT [DISEASE_LIST] [LOG_DIR]"
  )
}

package_root <- normalizePath(args[1])
source(file.path(package_root, "config.R"))

disease_manifest <- if (length(args) >= 2L) {
  args[2]
} else {
  file.path(package_root, "run_state", "diseases.txt")
}

log_dir <- if (length(args) >= 3L) {
  args[3]
} else {
  file.path(package_root, "run_state")
}

if (!file.exists(disease_manifest)) {
  stop("Disease manifest not found: ", disease_manifest)
}

disease_codes <- scan(disease_manifest, what = "", quiet = TRUE)
if (!length(disease_codes)) stop("Disease manifest is empty")
if (anyDuplicated(disease_codes)) stop("Disease manifest contains duplicates")
if (!all(grepl("^[A-Z][0-9][0-9]$", disease_codes))) {
  stop("Disease manifest contains invalid ICD-10 prefixes")
}

# ------------------------------------------------------------
# Build the expected source-file list for every disease
# ------------------------------------------------------------

source_files <- unlist(lapply(disease_codes, function(code) {
  sample_dir <- file.path(
    GCTA,
    code,
    paste0(code, "_incident_whiteBritish_nonrel"),
    "samples"
  )

  c(
    file.path(
      GCTA,
      "complete_icd_audit",
      "per_icd",
      code,
      "integrated_sample_information.tsv"
    ),
    file.path(sample_dir, paste0(code, "_0to10y.pheno.txt")),
    file.path(
      sample_dir,
      paste0(code, ".0to10y.phecodex_validInput_basicGRM.keep.txt")
    )
  )
}))

missing_files <- source_files[!file.exists(source_files)]
if (length(missing_files)) {
  stop(
    "Missing disease source files:\n",
    paste(missing_files, collapse = "\n")
  )
}

# ------------------------------------------------------------
# Save a small provenance table for the run
# ------------------------------------------------------------

dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

source_table <- data.table(
  path = source_files,
  size = file.info(source_files)$size,
  mtime = file.info(source_files)$mtime
)

fwrite(
  source_table,
  file.path(log_dir, "disease_sources.tsv"),
  sep = "\t"
)

cat("============================================================\n")
cat("Disease source preflight complete\n")
cat("============================================================\n")
cat("Diseases checked: ", length(disease_codes), "\n", sep = "")
cat("Files checked:    ", length(source_files), "\n", sep = "")
cat("Manifest:         ", disease_manifest, "\n", sep = "")
cat("Provenance table: ", file.path(log_dir, "disease_sources.tsv"), "\n", sep = "")
