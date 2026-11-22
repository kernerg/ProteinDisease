# Input preparation settings. Edit the six input filenames for your export.
# SourceData is read-only; all generated files go beneath PD_RUN_ROOT.
source_root <- Sys.getenv("PD_SOURCE_ROOT")
results_root <- Sys.getenv("PD_RUN_ROOT")
code_root <- Sys.getenv("PD_EXPANDED_CODE_ROOT")
if (!nzchar(source_root) || !nzchar(results_root) || !nzchar(code_root)) {
  stop("Set PD_SOURCE_ROOT and PD_RUN_ROOT, then source tools/configure.sh")
}

# Shared definitions keep the non-medication covariates consistent with the
# existing preparation code. Age squared and selected medication classes are
# added later by shared/design.R for each disease and fitting sample.
legacy_root <- file.path(code_root, "shared/legacy")
source(file.path(legacy_root, "core/definitions/fixed_effects.R"), local = TRUE)
prepared_root <- file.path(results_root, "shared/preparation")
input_cfg <- list(
  package_root = legacy_root,
  source_data_root = source_root,
  raw_data_root = file.path(source_root, "raw"),
  intermediate_data_root = prepared_root,

  # These names match the authorized study exports currently on O2.
  # Other authorized users may supply their corresponding exports here.
  raw_olink = file.path(source_root, "raw/ukb/proteomics/ukb31063.olink_wide.tsv.gz"),
  white_british_ids = file.path(source_root, "raw/ukb/genetics/ukb31063.white_british_22006.ids.txt"),
  genotype_sample = file.path(source_root, "raw/ukb/genetics/ukb31063.autosomes.sample"),
  relatedness = file.path(source_root, "raw/ukb/genetics/ukb31063.relatedness.tsv.bgz"),
  covariates = file.path(source_root, "raw/ukb/covariates/ukb31063.covars.with_genetic_pcs.labs_alcohol.blood_pcs.tsv.gz"),
  death = file.path(source_root, "raw/ukb/outcomes/ukb31063.death.20231204.txt"),

  # The source builders run in order and read the preceding stage's outputs.
  build_root = file.path(prepared_root, "protein_space"),
  optional_large_export_root = file.path(prepared_root, "optional_residualized_proteomes"),

  # Study sample sizes are validation targets, not sampling instructions.
  expected_raw_olink_n = 53070L,
  expected_canonical_n = 43738L,
  expected_canonical_p = 2923L,
  expected_broad_eligible_n = 43619L,
  expected_after_relatedness_n = 42590L,
  expected_after_missingness_n = 33140L,
  expected_after_genotype_n = 33102L,
  expected_paper_n = 31082L,

  individual_protein_missingness_max = 0.10,
  kinship_threshold = 0.0442,
  complete_followup_years = 10,
  days_per_year = 365.25,
  quantitative_covariates = CANONICAL_QUANTITATIVE_COVARIATES,
  categorical_covariates = CANONICAL_CATEGORICAL_COVARIATES,
  baseline_date_column = "BASELINE_PROTEIN_DATE",
  numeric_tolerance = 1e-7,
  basis_eigen_tolerance = 1e-10,
  geometry_eigen_tolerance = 1e-12,
  max_ppc = 10L
)
