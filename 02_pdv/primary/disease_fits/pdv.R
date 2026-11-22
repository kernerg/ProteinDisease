# Fit one disease in the full sample (deletion 0) or after dropping one
# shared participant-jackknife group (deletions 1–50).
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Supply an ICD-10 code and deletion index (0–50).")
disease_code <- args[1]
deletion <- suppressWarnings(as.numeric(args[2]))
stopifnot(deletion %in% 0:50)

# Load the common low-rank REML engine and the shared design and calibration.
source(file.path(Sys.getenv("CANONICAL_PAPER_ROOT"),
                 "workflow/secondary/medication_adjustment/common.R"))
source("design.R")
source("calibration.R")
analysis <- inputs()
members <- fread("selected_pooled_class_members.tsv", data.table = FALSE)
stopifnot(disease_code %in% analysis$codes)

# The same retained rows and disease-specific covariates are used for both
# the threshold calibration and the REML fit. Age centering is recomputed
# after each deletion, along with the estimable fixed-effect columns.
retained <- which(deletion == 0L | analysis$group != deletion)
design <- expanded_design(analysis, members, disease_code, fit_rows = retained)
covariates <- design$C[retained, , drop = FALSE]

# Inputs are cumulative diagnoses at baseline, year 5 and year 10. Subtract
# the baseline indicator to construct incident status, and include baseline
# status as the second outcome so prevalent cases inform the bivariate fit.
diagnoses <- analysis$Y[[disease_code]][retained, , drop = FALSE]
outcomes <- cbind(D0_10 = diagnoses[, 3] - diagnoses[, 1], C0 = diagnoses[, 1])

# Initialize the quadratic-age threshold model from the linear-age fit.
# Use the full-interval multiplier for the first outcome in the REML fit.
linear_age <- fit_age_linear_temporal_model(
  diagnoses[, 1], diagnoses[, 2], diagnoses[, 3], covariates[, "AGE"]
)
thresholds <- fit_age_quadratic_threshold(diagnoses, covariates, design$age_center, linear_age)
scales <- interval_factors(diagnoses, thresholds$b)
full_factor <- scales$factor[scales$interval == "full"]

# Align proteins to the outcome rows, then scale them with the canonical
# kernel denominator. geometry() projects out the fixed effects and builds
# the low-rank basis that fit_one() uses for both outcome coordinates.
proteins <- readRDS(analysis$d$files$canonical_X)
protein_features <- proteins[analysis$d$canonical_row_index[retained], , drop = FALSE] /
  sqrt(analysis$d$full_kernel_denominator)
rm(proteins)
gc()
kernel_geometry <- geometry(protein_features, covariates)
fit <- fit_one(kernel_geometry, outcomes, full_factor, kernel_geometry$ne)

# Store the full-interval PDV and all interval factors for downstream jobs.
# Rename the temporary file only after it has been written in full.
output_dir <- "02_pdv/primary/disease_fits"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_path <- file.path(output_dir, sprintf("%s_%02d.tsv", disease_code, as.integer(deletion)))
result <- data.table(
  code = disease_code, replicate = as.integer(deletion), n_incident = sum(outcomes[, 1]),
  PDV = fit$H, prevalent_factor = scales$factor[1], early_factor = scales$factor[2],
  late_factor = scales$factor[3], full_factor = full_factor
)
temporary_path <- tempfile(pattern = "pdv-", tmpdir = output_dir)
fwrite(result, temporary_path, sep = "\t")
stopifnot(file.rename(temporary_path, output_path))
