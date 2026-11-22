#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

# ============================================================
# Reconstruct cumulative disease traits for one ICD-10 disease
# ============================================================
#
# Output for one disease:
#   eid, C0, C5, C10
#   + age-linear liability-model fit
#   + liability-scale multipliers for prevalent, 0-5y, 5-10y, 0-10y
#
# C0 follows the manuscript washout definition: target disease events occurring
# on or before day 183 after baseline protein measurement are treated as disease
# present at baseline.
#
# Usage:
#   Rscript fresh_build/prepare_traits.R PACKAGE_ROOT E11

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript fresh_build/prepare_traits.R PACKAGE_ROOT E11")
}

if (!nzchar(Sys.getenv("SLURM_JOB_ID"))) {
  stop("Run disease-trait reconstruction inside an O2 compute allocation")
}

package_root <- normalizePath(args[1])
code <- args[2]

if (!grepl("^[A-Z][0-9][0-9]$", code)) {
  stop("Invalid ICD-10 code: ", code)
}

source(file.path(package_root, "config.R"))
source(file.path(package_root, "workflow", "legacy", "fresh_build", "01_simulation_functions.R"))
source(file.path(package_root, "workflow", "legacy", "fresh_build", "01_define_temporal_cumulative_traits.R"))
source(file.path(package_root, "workflow", "legacy", "fresh_build", "liability_scales.R"))

# ------------------------------------------------------------
# Input files
# ------------------------------------------------------------

sample_file <- file.path(
  LEGACY_INTEGRATED_SAMPLE_ROOT,
  code,
  "integrated_sample_information.tsv"
)

paper_file <- file.path(
  INPUT_BUILD_ROOT,
  "03_paper_cohort",
  "paper_cohort_fixed_effects.rds"
)
fixed_design_file <- file.path(
  INPUT_BUILD_ROOT,
  "03_paper_cohort",
  "fixed_effect_design.tsv.gz"
)

for (f in c(sample_file, paper_file, fixed_design_file)) {
  if (!file.exists(f)) stop("Missing input: ", f)
}

output_file <- file.path(DISEASE_TRAIT_ROOT, paste0(code, ".rds"))
if (file.exists(output_file)) {
  stop(
    "Trait output already exists. Preserve/archive it before an explicit retry: ",
    output_file
  )
}

dir.create(DISEASE_TRAIT_ROOT, recursive = TRUE, showWarnings = FALSE)

cat("============================================================\n")
cat("Prepare cumulative disease traits\n")
cat("============================================================\n")
cat("Disease:      ", code, "\n", sep = "")
cat("Sample file:  ", sample_file, "\n", sep = "")
cat("Paper cohort: ", paper_file, "\n", sep = "")
cat("Output:       ", output_file, "\n\n", sep = "")

# ------------------------------------------------------------
# 1. Reconstruct target-disease cumulative phenotypes
# ------------------------------------------------------------
#
# We use target-only disease status here.  Related-PhecodeX disease is NOT
# promoted to target prevalence in the primary fresh route.

phenotype_details_dir <- file.path(
  DISEASE_TRAIT_ROOT,
  paste0(code, "_details")
)

pheno <- define_temporal_cumulative_traits(
  sample_info_file = sample_file,
  icd10 = code,
  out_dir = phenotype_details_dir,
  require_base_qc = TRUE,
  apply_related_prevalent = FALSE,
  related_prevalent_within_days = 183L,
  verbose = TRUE
)

# ------------------------------------------------------------
# 2. Apply the manuscript 183-day baseline/washout definition
# ------------------------------------------------------------

pheno[, C0 := as.integer(!is.na(days_to_event) & days_to_event <= 183)]
pheno[, `:=`(
  C5 = pmax(C5, C0),
  C10 = pmax(C10, C0),
  eid = as.character(eid)
)]

if (anyDuplicated(pheno$eid)) stop("Duplicate EIDs in reconstructed traits")

# ------------------------------------------------------------
# 3. Restrict/reorder to the common paper cohort
# ------------------------------------------------------------

paper <- readRDS(paper_file)
participant_index <- match(as.character(paper$eid), pheno$eid)
if (anyNA(participant_index)) {
  stop("Paper cohort IDs missing from reconstructed disease traits")
}

traits <- pheno[
  participant_index,
  .(eid, C0, C5, C10)
]
traits[, AGE := as.numeric(paper$age)]

fixed_design <- fread(fixed_design_file)
fixed_design[, eid := as.character(eid)]
fxj <- match(traits$eid,fixed_design$eid)
if(anyNA(fxj)) stop("Paper cohort IDs missing from canonical fixed-effect design")
fixed_design <- fixed_design[fxj]
if(!identical(as.character(fixed_design$eid),as.character(traits$eid)))
  stop("Fixed-effect design ordering failure")
nonage_fixed_columns <- setdiff(names(fixed_design),c("eid","(Intercept)","AGE"))
if(!length(nonage_fixed_columns)) stop("No non-age fixed-effect columns found")
X_nonage <- as.matrix(fixed_design[, ..nonage_fixed_columns])
storage.mode(X_nonage) <- "double"

if (anyNA(traits)) stop("Missing values remain in common-cohort disease traits")
if (!all(traits$C0 <= traits$C5) || !all(traits$C5 <= traits$C10)) {
  stop("Cumulative phenotypes are not nested")
}
if (!all(as.matrix(traits[, .(C0, C5, C10)]) %in% c(0, 1))) {
  stop("Cumulative phenotypes are not binary")
}

# ------------------------------------------------------------
# 4. Fit the age-linear threshold model and calculate scales
# ------------------------------------------------------------

age_fit <- fit_age_linear_temporal_model(
  traits$C0,
  traits$C5,
  traits$C10,
  traits$AGE
)

all_fixed_effects_fit <- fit_all_fixed_effects_temporal_model(
  traits$C0,traits$C5,traits$C10,traits$AGE,
  X_nonage,age_fit=age_fit
)

scales <- make_scales_v5(
  traits,age_fit,
  all_fixed_fit=all_fixed_effects_fit,
  all_fixed_X=X_nonage
)

# ------------------------------------------------------------
# 5. Save one self-contained disease object + readable summaries
# ------------------------------------------------------------

output_object <- c(
  as.list(traits[, .(eid, C0, C5, C10)]),
  list(
    liability_scales = scales$table,
    age_fit = age_fit,
    all_fixed_effects_fit = all_fixed_effects_fit,
    code = code,
    source_hashes = tools::md5sum(c(sample_file, paper_file, fixed_design_file)),
    definition = paste(
      "Target-only cumulative traits; baseline includes target events",
      "through day 183; rebuilt from integrated sample records"
    )
  )
)

saveRDS(output_object, output_file, compress = FALSE)

case_counts <- data.table(
  trait = c("C0", "C5", "C10"),
  n_cases = colSums(as.matrix(traits[, .(C0, C5, C10)]))
)

fwrite(
  case_counts,
  file.path(DISEASE_TRAIT_ROOT, paste0(code, "_case_counts.tsv")),
  sep = "\t"
)

fwrite(
  scales$table,
  file.path(DISEASE_TRAIT_ROOT, paste0(code, "_liability_scales.tsv")),
  sep = "\t"
)

cat("\nTrait reconstruction complete.\n")
print(case_counts)
cat("Saved: ", output_file, "\n", sep = "")
