# ============================================================
# ProteinDisease_Paper — source/intermediate input configuration
# ============================================================
#
# RAW_DATA_ROOT:
#   immutable/source-level files only
#
# INTERMEDIATE_DATA_ROOT:
#   deterministic generated inputs worth preserving outside scratch
#
# Recomputable scientific results are written under RESULTS_ROOT in config.R.
# ============================================================

SOURCE_DATA_ROOT <- Sys.getenv("PD_SOURCE_ROOT")
RAW_DATA_ROOT <- file.path(SOURCE_DATA_ROOT, "raw")
INTERMEDIATE_DATA_ROOT <- file.path(SOURCE_DATA_ROOT, "intermediate")
RESULTS_ROOT <- Sys.getenv("PROTEINDISEASE_PAPER_RESULTS_ROOT")

PACKAGE_ROOT <- Sys.getenv(
  "PROTEINDISEASE_PAPER_PACKAGE_ROOT",
  unset = file.path(Sys.getenv("CANONICAL_PAPER_ROOT"), "archive/fresh_regeneration_20261010/code")
)
source(file.path(PACKAGE_ROOT, "core", "definitions", "fixed_effects.R"), local=TRUE)

input_cfg <- list(
  package_root = PACKAGE_ROOT,
  source_data_root = SOURCE_DATA_ROOT,
  raw_data_root = RAW_DATA_ROOT,
  intermediate_data_root = INTERMEDIATE_DATA_ROOT,

  # ----------------------------------------------------------
  # Permanent raw source-level files
  # ----------------------------------------------------------
  raw_olink = file.path(
    RAW_DATA_ROOT,
    "ukb/proteomics/ukb31063.olink_wide.tsv.gz"
  ),

  white_british_ids = file.path(
    RAW_DATA_ROOT,
    "ukb/genetics/ukb31063.white_british_22006.ids.txt"
  ),

  genotype_sample = file.path(
    RAW_DATA_ROOT,
    "ukb/genetics/ukb31063.autosomes.sample"
  ),

  relatedness = file.path(
    RAW_DATA_ROOT,
    "ukb/genetics/ukb31063.relatedness.tsv.bgz"
  ),

  covariates = file.path(
    RAW_DATA_ROOT,
    "ukb/covariates/ukb31063.covars.with_genetic_pcs.labs_alcohol.blood_pcs.tsv.gz"
  ),

  death = file.path(
    RAW_DATA_ROOT,
    "ukb/outcomes/ukb31063.death.20231204.txt"
  ),

  # ----------------------------------------------------------
  # Permanent generated/model-ready protein-space inputs
  # ----------------------------------------------------------
  build_root = file.path(
    INTERMEDIATE_DATA_ROOT,
    "protein_space"
  ),

  # Explicit residualized protein matrices are redundant/large and remain
  # scratch outputs rather than durable intermediates.
  optional_large_export_root = file.path(
    RESULTS_ROOT,
    "PPC",
    "secondary",
    "optional_intermediates",
    "ppc_residualized_proteomes"
  ),

  # ----------------------------------------------------------
  # Audited sample/protein expectations
  # ----------------------------------------------------------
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

  # Single source of truth: canonical/fixed_effects.R
  quantitative_covariates = CANONICAL_QUANTITATIVE_COVARIATES,
  categorical_covariates = CANONICAL_CATEGORICAL_COVARIATES,

  baseline_date_column = "BASELINE_PROTEIN_DATE",

  numeric_tolerance = 1e-7,
  basis_eigen_tolerance = 1e-10,
  geometry_eigen_tolerance = 1e-12,
  max_ppc = 10L
)
