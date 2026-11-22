# ============================================================
# ProteinDisease_Paper — central analysis configuration
# ============================================================
#
# Storage contract
# ----------------
# Code:
#   /n/groups/price/gaspard/ProteinDisease_Paper/archive/all_fixed_primary_20261014/code
#
# Source data (permanent):
#   /n/groups/price/gaspard/ProteinDisease_Paper_SourceData/raw
#
# Deterministic intermediate data worth preserving (permanent):
#   /n/groups/price/gaspard/ProteinDisease_Paper_SourceData/intermediate
#
# Recomputable analysis results (scratch):
#   /n/scratch/users/g/gak638/backup/ProteinDisease_Paper
#
# Results are organized ANALYSIS FIRST, then primary/secondary.
# ============================================================

# Historical GCTA tree retained only while legacy inputs are being migrated.
# New ProteinDisease_Paper results MUST NOT be written here.
LEGACY_GCTA_ROOT <- file.path(Sys.getenv("PD_AUXILIARY_RESULTS_ROOT"), "backup/reml/GCTA")
GCTA <- LEGACY_GCTA_ROOT  # compatibility alias for scripts still reading legacy inputs
UKB  <- Sys.getenv("PD_UKB_ROOT")  # temporary legacy source location

PACKAGE_ROOT <- Sys.getenv(
  "PROTEINDISEASE_PAPER_PACKAGE_ROOT",
  unset = Sys.getenv("PD_ARCHIVED_CODE_ROOT")
)

# Canonical ordinary fixed effects used by every paper section.
source(file.path(PACKAGE_ROOT, "core", "definitions", "fixed_effects.R"), local=TRUE)

SOURCE_DATA_ROOT <- Sys.getenv("PD_SOURCE_ROOT")
RAW_DATA_ROOT <- file.path(SOURCE_DATA_ROOT, "raw")
INTERMEDIATE_DATA_ROOT <- file.path(SOURCE_DATA_ROOT, "intermediate")

RESULTS_ROOT <- Sys.getenv("PROTEINDISEASE_PAPER_RESULTS_ROOT", unset=Sys.getenv("PROTEINDISEASE_PAPER_RESULTS_ROOT"))

# ------------------------------------------------------------------
# Analysis-first result hierarchy
# ------------------------------------------------------------------
# Every manuscript section has explicit primary/secondary result folders.
# Simulation fits retain their historical computational roots for now, but
# manuscript-facing collected summaries are written under these canonical
# primary/secondary folders.
SIMULATION_ROOT <- file.path(RESULTS_ROOT, "Simulation")
SIMULATION_PRIMARY_ROOT <- file.path(SIMULATION_ROOT, "primary")
SIMULATION_SECONDARY_ROOT <- file.path(SIMULATION_ROOT, "secondary")

PDV_ROOT <- file.path(RESULTS_ROOT, "PDV")
PDV_PRIMARY_ROOT <- file.path(PDV_ROOT, "primary")
PDV_SECONDARY_ROOT <- file.path(PDV_ROOT, "secondary")
# Canonical primary 0-10 y estimator: bivariate unbounded low-rank REML.
# The PSD-constrained cumulative fit under PDV_PRIMARY_ROOT is retained as the
# numerical reference/initializer; the reported canonical estimator has its own
# explicit primary result directory.
# Primary result 1: headline full-proteome PDV.
PDV_PRIMARY_OVERALL_ROOT <- file.path(PDV_PRIMARY_ROOT, "01_overall_pdv")
PDV_PRIMARY_POINT_ESTIMATE_ROOT <- file.path(PDV_PRIMARY_OVERALL_ROOT, "point_estimates")
PDV_PRIMARY_OVERALL_SUMMARY_ROOT <- file.path(PDV_PRIMARY_OVERALL_ROOT, "summary")
PDV_BIVARIATE_UNBOUNDED_ROOT <- file.path(
  PDV_PRIMARY_POINT_ESTIMATE_ROOT,
  "bivariate_unbounded_lowrank_reml"
)

# Primary result 2: disease/proteomic information across natural PPC axes.
PDV_PPC_ARCHITECTURE_ROOT <- file.path(
  PDV_PRIMARY_ROOT,
  "02_ppc_architecture"
)
# PSD-constrained cumulative (C0,C10) fit is a secondary numerical/reference
# analysis, not the reported primary estimator.
PDV_PPC_CHARACTERIZATION_ROOT <- file.path(
  PDV_SECONDARY_ROOT,
  "01_ppc_characterization"
)
PDV_FIXED_EFFECT_SENSITIVITY_RESULT_ROOT <- file.path(
  PDV_SECONDARY_ROOT,
  "02_fixed_effect_sensitivity"
)
PDV_ALTERNATIVE_LIABILITY_ROOT <- file.path(
  PDV_SECONDARY_ROOT,
  "03_alternative_liability_models"
)
PDV_AGE_INVARIANT_ROOT <- file.path(
  PDV_ALTERNATIVE_LIABILITY_ROOT,
  "age_invariant_liability"
)
PDV_ALTERNATIVE_REML_ROOT <- file.path(
  PDV_SECONDARY_ROOT,
  "04_alternative_reml_constraints"
)
PDV_PSD_CONSTRAINED_REFERENCE_ROOT <- file.path(
  PDV_ALTERNATIVE_REML_ROOT,
  "psd_constrained_bivariate_C0_C10"
)
PDV_DIRECT_INCIDENCE_GCTA_ROOT <- file.path(
  PDV_SECONDARY_ROOT,
  "05_direct_incidence_gcta"
)
PDV_FOLLOWUP_SENSITIVITY_ROOT <- file.path(
  PDV_SECONDARY_ROOT,
  "06_followup_sensitivity"
)
PDV_ESTIMATOR_COMPARISONS_ROOT <- file.path(
  PDV_SECONDARY_ROOT,
  "07_estimator_comparisons"
)
PDV_DIRECT_INCIDENCE_COMPARISON_ROOT <- file.path(
  PDV_ESTIMATOR_COMPARISONS_ROOT,
  "direct_incidence"
)
# Historical output root retained only to locate/audit pre-refactor results.
PDV_LEGACY_MODEL_D_ROOT <- file.path(PDV_ALTERNATIVE_REML_ROOT, "model_D_robustness")
PDV_SNP_BIVARIATE_UNBOUNDED_ROOT <- file.path(PDV_SECONDARY_ROOT, "bivariate_unbounded_lowrank_reml_snp")
PDV_ESTIMATOR_COMPARISON_ROOT <- file.path(PDV_ESTIMATOR_COMPARISONS_ROOT, "all_estimators")
# Simulation output contract.  The only top-level result branches are
# Simulation/primary and Simulation/secondary.  Primary contains analyses that
# feed the main simulation figure; secondary contains supporting/mechanistic
# diagnostics derived from the primary simulation replicates.
SIMULATION_PDV_ESTIMATOR_ROOT <- file.path(
  SIMULATION_PRIMARY_ROOT, "pdv_estimator_validation"
)
SIMULATION_RP_ONESTEP_ROOT <- file.path(
  SIMULATION_PRIMARY_ROOT, "rp_onestep_validation"
)
SIMULATION_AGE_LIABILITY_ROOT <- file.path(
  SIMULATION_PRIMARY_ROOT, "age_liability_transform_validation"
)
SIMULATION_PREVALENT_EXCLUSION_BIAS_ROOT <- file.path(
  SIMULATION_SECONDARY_ROOT, "prevalent_exclusion_bias"
)
SIMULATION_BIVARIATE_TRIVARIATE_CONCORDANCE_ROOT <- file.path(
  SIMULATION_SECONDARY_ROOT, "bivariate_trivariate_concordance"
)
SIMULATION_METHOD_COMPARISON_ROOT <- file.path(
  SIMULATION_SECONDARY_ROOT, "method_comparison"
)

# Backward-compatible aliases used by the existing simulation implementation.
# These aliases point to the canonical primary result folders above; no outputs
# should be written directly under Simulation/ outside primary/secondary.
SIMULATION_PDV_RP_ROOT <- SIMULATION_PDV_ESTIMATOR_ROOT
SIMULATION_PDV_RP_GEOMETRY_ROOT <- file.path(INTERMEDIATE_DATA_ROOT, "simulation", "pdv_rp_validation")
SIMULATION_PDV_RP_BASE_SEED <- 20260929L
SIMULATION_PDV_RP_INITIAL_REPS <- 50L
SIMULATION_PDV_RP_FULL_INITIAL_REPS <- 100L
SIMULATION_PDV_RP_MAX_REPS <- 2000L
SIMULATION_PDV_RP_ARRAY_CONCURRENCY <- 20L
SIMULATION_PDV_RP_MAXIT <- 1800L
SIMULATION_PDV_RP_RP_MAXIT <- 1500L
SIMULATION_PDV_RP_UNIVARIATE_MAXIT <- 800L
SIMULATION_PDV_RP_TARGET_PDV_BIAS_MCSE <- 0.005
SIMULATION_PDV_RP_TARGET_BIV_TRI_MCSE <- 0.0025
SIMULATION_PDV_RP_TARGET_RP_BIAS_MCSE <- 0.02
SIMULATION_PDV_RP_RP1_MIN_REPS <- 500L
SIMULATION_PDV_RP_PILOT_N <- 8000L
SIMULATION_PDV_RP_PILOT_P <- 300L
SIMULATION_PDV_RP_PILOT_MODULES <- 15L
SIMULATION_PDV_RP_FULL_N <- 30000L
SIMULATION_PDV_RP_FULL_P <- 1000L
SIMULATION_PDV_RP_FULL_MODULES <- 25L
SIMULATION_PDV_RP_MODULE_RHO <- 0.30

# Main-figure validation of the liability transformation as the fraction of
# liability variance explained by age changes.  The existing simulation fits
# are reused and collected under both age-aware and age-invariant transforms.
SIMULATION_PDV_AGE_R2_ROOT <- SIMULATION_AGE_LIABILITY_ROOT
SIMULATION_PDV_AGE_R2_VALUES <- c(
  0.01,
  0.05,
  0.10,
  0.20,
  0.40
)
SIMULATION_PDV_AGE_R2_REPS <- 100L
SIMULATION_PDV_AGE_R2_TRUE <- 0.20
SIMULATION_PDV_AGE_R2_K0 <- 0.05
SIMULATION_PDV_AGE_R2_BASE_SEED <- 20261008L
SIMULATION_PDV_AGE_R2_ARRAY_CONCURRENCY <- 20L

# Backward-compatible PPC variable names.
# PPC is scientifically and physically part of the PDV result tree.
PPC_ROOT <- PDV_ROOT
PPC_PRIMARY_ROOT <- PDV_PPC_ARCHITECTURE_ROOT
PPC_SECONDARY_ROOT <- PDV_PPC_CHARACTERIZATION_ROOT

LOCALIZATION_ROOT <- file.path(RESULTS_ROOT, "Localization")
LOCALIZATION_PRIMARY_ROOT <- file.path(LOCALIZATION_ROOT, "primary")
LOCALIZATION_SECONDARY_ROOT <- file.path(LOCALIZATION_ROOT, "secondary")
LOCALIZATION_BIVARIATE_UNBOUNDED_PRIMARY_ROOT <- file.path(
  LOCALIZATION_PRIMARY_ROOT, "bivariate_unbounded_C0_C10minusC0"
)

PREDICTION_ROOT <- file.path(RESULTS_ROOT, "Prediction")
PREDICTION_PRIMARY_ROOT <- file.path(PREDICTION_ROOT, "primary")
PREDICTION_SECONDARY_ROOT <- file.path(PREDICTION_ROOT, "secondary")
# Main prediction analysis: same common cohort, C0/C10 phenotype representation,
# age-linear liability scale and full-kernel PDV denominator as the primary
# bivariate PDV analysis.  The historical direct-incidence disease-free risk-set
# predictor is retained below as a secondary analysis.
# Canonical primary prediction: nested-cross-fit hybrid top-k fixed proteins +
# remaining proteome random, with the random component fit by bivariate
# unbounded low-rank REML in (C0, D0_10=C10-C0).
PREDICTION_HYBRID_PRIMARY_ROOT <- file.path(
  PREDICTION_PRIMARY_ROOT, "hybrid_topK_fixed_remainder_bivariate_unbounded_C0_C10minusC0"
)
# Historical result paths are retained unchanged for reproducibility. They are
# secondary conceptually, but existing outputs are not relocated by this migration.
PREDICTION_BIVARIATE_PRIMARY_ROOT <- file.path(PREDICTION_PRIMARY_ROOT, "bivariate")
PREDICTION_CZ_PRIMARY_ROOT <- file.path(PREDICTION_BIVARIATE_PRIMARY_ROOT, "cz")
PREDICTION_UNIVARIATE_RISKSET_ROOT <- file.path(PREDICTION_SECONDARY_ROOT, "univariate_riskset")
PREDICTION_CZ_UNIVARIATE_RISKSET_ROOT <- file.path(PREDICTION_SECONDARY_ROOT, "cz", "univariate_riskset")

CROSS_MODALITY_ROOT <- file.path(RESULTS_ROOT, "Cross-modality")
CROSS_MODALITY_PRIMARY_ROOT <- file.path(CROSS_MODALITY_ROOT, "primary")
CROSS_MODALITY_SECONDARY_ROOT <- file.path(CROSS_MODALITY_ROOT, "secondary")

TEMPORAL_ROOT <- file.path(RESULTS_ROOT, "Temporal")
TEMPORAL_PRIMARY_ROOT <- file.path(TEMPORAL_ROOT, "primary")
TEMPORAL_BROAD_WINDOW_ROOT <- file.path(TEMPORAL_PRIMARY_ROOT, "broad_window")
TEMPORAL_CONTINUOUS_TIME_ROOT <- file.path(TEMPORAL_PRIMARY_ROOT, "continuous_time")
TEMPORAL_SECONDARY_ROOT <- file.path(TEMPORAL_ROOT, "secondary")

# Canonical broad-window temporal estimator: trivariate unbounded low-rank REML
# in (D0_5=C5-C0, D5_10=C10-C5, C0), plus unbounded one-step rP/rG inference.
TEMPORAL_TRIVARIATE_UNBOUNDED_ROOT <- file.path(
  TEMPORAL_PRIMARY_ROOT, "trivariate_unbounded_C0_C5minusC0_C10minusC5"
)
TEMPORAL_TRIVARIATE_UNBOUNDED_BROAD_WINDOW_ROOT <- file.path(TEMPORAL_TRIVARIATE_UNBOUNDED_ROOT, "broad_window")
# Historical Model-D / continuous-time result roots are retained only for
# compatibility with already-generated secondary analyses.
TEMPORAL_MODEL_D_ROOT <- file.path(TEMPORAL_PRIMARY_ROOT, "model_D")
TEMPORAL_MODEL_D_BROAD_WINDOW_ROOT <- file.path(TEMPORAL_MODEL_D_ROOT, "broad_window")
TEMPORAL_MODEL_D_CONTINUOUS_TIME_ROOT <- file.path(TEMPORAL_MODEL_D_ROOT, "continuous_time")
TEMPORAL_TRIVARIATE_UNBOUNDED_CONTINUOUS_TIME_ROOT <- TEMPORAL_MODEL_D_CONTINUOUS_TIME_ROOT
# Existing common-SNP spectral cache/inputs from the validated temporal branch.
TEMPORAL_SNP_CACHE_ROOT <- file.path(INTERMEDIATE_DATA_ROOT, "genetics", "temporal_common_snp_fullrank")
TEMPORAL_SNP_COMMON_CACHE <- file.path(TEMPORAL_SNP_CACHE_ROOT, "common_snp_fullrank_spectral_cache.rds")
TEMPORAL_SNP_MODEL_INPUT_ROOT <- file.path(TEMPORAL_SNP_CACHE_ROOT, "model_inputs")
TEMPORAL_SNP_C_FIT_ROOT <- file.path(TEMPORAL_SECONDARY_ROOT, "common_snp", "fullrank_trivariate_reml")
# Historical diagnostic path retained for provenance; canonical trivariate fits do not reuse it.
TEMPORAL_TRIVARIATE_UNBOUNDED_DIAGNOSTIC_FAST_ROOT <- file.path(TEMPORAL_ROOT, "diagnostics", "model_D_interval_basis_fast")
TEMPORAL_MODEL_D_DIAGNOSTIC_FAST_ROOT <- TEMPORAL_TRIVARIATE_UNBOUNDED_DIAGNOSTIC_FAST_ROOT

# >>> TEMPORAL_CANONICAL_ARCHITECTURE_20261008 >>>
# Persistent model-ready protein temporal inputs. The shared full-proteome
# spectral geometry remains INPUT_BUILD_ROOT/04_analysis_geometry.
TEMPORAL_PRIMARY_PROTEIN_MODEL_INPUT_ROOT <- file.path(
  INTERMEDIATE_DATA_ROOT, "temporal", "protein",
  "full_proteome_trivariate_C0_C5_C10", "model_inputs"
)

# Manuscript-primary protein temporal results.
TEMPORAL_PRIMARY_TRIVARIATE_UNBOUNDED_ROOT <- file.path(
  TEMPORAL_PRIMARY_ROOT,
  "trivariate_unbounded_lowrank_reml_C0_C5minusC0_C10minusC5"
)
TEMPORAL_PRIMARY_TRIVARIATE_UNBOUNDED_PROTEIN_ROOT <- file.path(
  TEMPORAL_PRIMARY_TRIVARIATE_UNBOUNDED_ROOT, "protein"
)
TEMPORAL_PRIMARY_TRIVARIATE_UNBOUNDED_JACKKNIFE_ROOT <- file.path(
  TEMPORAL_PRIMARY_TRIVARIATE_UNBOUNDED_PROTEIN_ROOT,
  "group_jackknife", "50groups_seed20261007"
)

# Secondary temporal analyses.
TEMPORAL_SECONDARY_PSD_TRIVARIATE_PROTEIN_ROOT <- file.path(
  TEMPORAL_SECONDARY_ROOT, "psd_constrained_trivariate_C0_C5_C10", "protein"
)
TEMPORAL_SECONDARY_COMMON_SNP_TRIVARIATE_UNBOUNDED_ROOT <- file.path(
  TEMPORAL_SECONDARY_ROOT, "common_snp",
  "trivariate_unbounded_lowrank_reml_C0_C5minusC0_C10minusC5"
)
TEMPORAL_SECONDARY_COMMON_SNP_PSD_REFERENCE_ROOT <- file.path(
  TEMPORAL_SECONDARY_ROOT, "common_snp", "psd_constrained_trivariate_C0_C5_C10"
)
TEMPORAL_SECONDARY_CONTINUOUS_TIME_ROOT <- file.path(
  TEMPORAL_SECONDARY_ROOT, "continuous_time_unbounded_linear_random_regression"
)
TEMPORAL_SECONDARY_CONTINUOUS_TIME_COMPARISON_ROOT <- file.path(
  TEMPORAL_SECONDARY_CONTINUOUS_TIME_ROOT, "primary_comparability"
)
TEMPORAL_SECONDARY_CONTINUOUS_TIME_PSD_REFERENCE_ROOT <- file.path(
  TEMPORAL_SECONDARY_ROOT, "continuous_time_PSD_reference"
)

# Compatibility aliases for validated historical backends. New canonical code
# above uses the explicit roots directly.
TEMPORAL_SNP_C_FIT_ROOT <- TEMPORAL_SECONDARY_COMMON_SNP_PSD_REFERENCE_ROOT
TEMPORAL_CONTINUOUS_TIME_ROOT <- TEMPORAL_SECONDARY_CONTINUOUS_TIME_PSD_REFERENCE_ROOT
TEMPORAL_MODEL_D_CONTINUOUS_TIME_ROOT <- TEMPORAL_SECONDARY_CONTINUOUS_TIME_ROOT
TEMPORAL_TRIVARIATE_UNBOUNDED_CONTINUOUS_TIME_ROOT <- TEMPORAL_SECONDARY_CONTINUOUS_TIME_ROOT
# <<< TEMPORAL_CANONICAL_ARCHITECTURE_20261008 <<<

LOG_ROOT <- file.path(RESULTS_ROOT, "_logs")
COLLECTION_ROOT <- file.path(RESULTS_ROOT, "Collection")
FULL_COLLECTION_ROOT <- file.path(COLLECTION_ROOT, "full_collect")

# Manuscript-facing section collection roots.  These contain compact summary
# tables with the quantities reported in the paper, distinct from disease-level
# fit collections stored deeper in each analysis tree.
SIMULATION_PRIMARY_COLLECTION_ROOT <- file.path(SIMULATION_PRIMARY_ROOT, "collection")
SIMULATION_SECONDARY_COLLECTION_ROOT <- file.path(SIMULATION_SECONDARY_ROOT, "collection")
PDV_PRIMARY_COLLECTION_ROOT <- file.path(PDV_PRIMARY_ROOT, "collection")
PDV_SECONDARY_COLLECTION_ROOT <- file.path(PDV_SECONDARY_ROOT, "collection")
LOCALIZATION_PRIMARY_COLLECTION_ROOT <- file.path(LOCALIZATION_PRIMARY_ROOT, "collection")
LOCALIZATION_SECONDARY_COLLECTION_ROOT <- file.path(LOCALIZATION_SECONDARY_ROOT, "collection")
PREDICTION_PRIMARY_COLLECTION_ROOT <- file.path(PREDICTION_PRIMARY_ROOT, "collection")
PREDICTION_SECONDARY_COLLECTION_ROOT <- file.path(PREDICTION_SECONDARY_ROOT, "collection")
CROSS_MODALITY_PRIMARY_COLLECTION_ROOT <- file.path(CROSS_MODALITY_PRIMARY_ROOT, "collection")
CROSS_MODALITY_SECONDARY_COLLECTION_ROOT <- file.path(CROSS_MODALITY_SECONDARY_ROOT, "collection")
TEMPORAL_PRIMARY_COLLECTION_ROOT <- file.path(TEMPORAL_PRIMARY_ROOT, "collection")
TEMPORAL_SECONDARY_COLLECTION_ROOT <- file.path(TEMPORAL_SECONDARY_ROOT, "collection")

# Canonical 50-group participant jackknife for the primary 0-10y PDV mean.
PDV_PRIMARY_GROUP_JACKKNIFE_ROOT <- file.path(
  PDV_PRIMARY_OVERALL_ROOT,
  "group_jackknife",
  "50groups_seed20261007",
  "canonical_bivariate_unbounded_C0_C10minusC0"
)

# Compatibility aliases used by existing code.  These all point to the new
# hierarchy above; no new result should be written to the old GCTA tree.
OUTROOT <- PDV_PRIMARY_ROOT
PPC_AXES_OUTROOT <- PPC_PRIMARY_ROOT
PREDICTION_PPC_REPRESENTATION_ROOT <- file.path(PREDICTION_SECONDARY_ROOT, "ppc_representation")
PREDICTION_OUTROOT <- Sys.getenv(
  "PROTEINDISEASE_PAPER_PREDICTION_OUTROOT",
  unset = PREDICTION_PRIMARY_ROOT
)
LOCALIZATION_OUTROOT <- LOCALIZATION_PRIMARY_ROOT
LOCALIZATION_PPC1_SENSITIVITY_ROOT <- file.path(
  LOCALIZATION_SECONDARY_ROOT, "ppc1_adjusted"
)

DISEASE_LIST <- file.path(PACKAGE_ROOT, "workflow", "legacy", "fresh_build", "diseases.txt")

PRIMARY_INTERVAL        <- "0-10 years"
PRIMARY_LIABILITY_MODEL <- "all_fixed_effects"
SENSITIVITY_LIABILITY_MODELS <- c("age_linear", "age_invariant")
MAX_PPC                 <- 10L
EXPECTED_DISEASES       <- 125L

# ------------------------------------------------------------------
# Permanent intermediate inputs generated from raw source data
# ------------------------------------------------------------------
INPUT_BUILD_ROOT <- file.path(INTERMEDIATE_DATA_ROOT, "protein_space")

# PDV deterministic intermediates.  The full-proteome spectral geometry is a
# single phenotype-independent object shared by all diseases; disease-specific
# C0/C10 sufficient-statistic inputs are durable SourceData intermediates.
PDV_SHARED_FULL_PROTEOME_GEOMETRY_ROOT <- file.path(
  INPUT_BUILD_ROOT, "04_analysis_geometry"
)
PDV_SHARED_FULL_PROTEOME_GEOMETRY_FILE <- file.path(
  PDV_SHARED_FULL_PROTEOME_GEOMETRY_ROOT, "geometry.rds"
)
PDV_SHARED_FULL_PROTEOME_SPECTRAL_BASIS_FILE <- file.path(
  PDV_SHARED_FULL_PROTEOME_GEOMETRY_ROOT, "spectral_basis.rds"
)
PDV_PRIMARY_BIVARIATE_INPUT_ROOT <- file.path(
  INTERMEDIATE_DATA_ROOT, "pdv", "full_proteome_bivariate_C0_C10", "model_inputs"
)
PDV_FIXED_EFFECT_SENSITIVITY_GEOMETRY_ROOT <- file.path(
  INTERMEDIATE_DATA_ROOT, "pdv", "fixed_effect_sensitivity", "full_proteome_geometry"
)
DISEASE_TRAIT_ROOT <- file.path(INTERMEDIATE_DATA_ROOT, "phenotypes", "disease_traits")
LIABILITY_TRANSFORM_SCALE_ROOT <- file.path(
  INTERMEDIATE_DATA_ROOT, "liability_transforms", "three_model_sensitivity"
)
LIABILITY_TRANSFORM_SENSITIVITY_ROOT <- file.path(
  COLLECTION_ROOT, "liability_transform_sensitivity"
)
GCTA_INPUT_ROOT <- file.path(INTERMEDIATE_DATA_ROOT, "gcta_inputs")

# Frozen phenotype records migrated with SHA-256 provenance; compatibility alias.
LEGACY_INTEGRATED_SAMPLE_ROOT <- file.path(
  INTERMEDIATE_DATA_ROOT, "phenotypes", "integrated_sample_records"
)

# Existing validated historical branch: READ ONLY / validation only.
NATURAL_ROOT <- file.path(
  LEGACY_GCTA_ROOT,
  "global_proteomics_whiteBritish/PPC_biological_modules/canonical_natural_v2"
)
V5_ROOT <- file.path(NATURAL_ROOT, "disease_PPC_partition_exact_v5")
V5_FIXED_K <- c(1L, 2L, 5L, 10L)

# ------------------------------------------------------------------
# Numerical controls
# ------------------------------------------------------------------
MAXIT                  <- 5000L
LOG_VARIANCE_LOWER     <- -25
LOG_VARIANCE_UPPER     <- 3
SOLUTION_NLL_TOLERANCE <- 0.01
EIGEN_TOLERANCE        <- 1e-12
IDENTITY_TOLERANCE     <- 1e-10
BIVARIATE_MAXIT        <- 4000L
MULTIVARIATE_MAXIT     <- 4000L

TEMPORAL_EARLY_INTERVAL <- "0-5 years"
TEMPORAL_LATE_INTERVAL  <- "5-10 years"

# ------------------------------------------------------------------
# Raw source paths used by active source-rebuilt branches
# ------------------------------------------------------------------
RAW_OLINK <- file.path(
  RAW_DATA_ROOT, "ukb", "proteomics", "ukb31063.olink_wide.tsv.gz"
)
RAW_PRIMARY_COVARIATES <- file.path(
  RAW_DATA_ROOT, "ukb", "covariates",
  "ukb31063.covars.with_genetic_pcs.labs_alcohol.blood_pcs.tsv.gz"
)
RAW_FIRST_OCCURRENCE_RDS <- file.path(
  RAW_DATA_ROOT, "ukb", "outcomes", "ukb31063.first_occurrence.rds"
)
RAW_PHECODEX_MAP <- file.path(
  RAW_DATA_ROOT, "reference", "phecodeX_unrolled_ICD_WHO.csv"
)

# ------------------------------------------------------------------
# Prediction
# ------------------------------------------------------------------
PREDICTION_N_FOLDS <- 5L
PREDICTION_FOLD_SEED <- 20260817L
# Primary bivariate fold fits use the same optimizer family/tolerance scale as
# the main bivariate PDV model. The historical univariate secondary route keeps
# its original 500-iteration control below.
PREDICTION_BIVARIATE_MAXIT <- BIVARIATE_MAXIT
PREDICTION_HYBRID_K_GRID <- c(0L,1L,2L,5L,10L)
PREDICTION_MAXIT <- 500L
PREDICTION_COVARIATE_FILE <- RAW_PRIMARY_COVARIATES

# Temporary legacy dependencies, retained explicitly until prediction/GCTA
# phenotype provenance is migrated to SourceData/intermediate.
PREDICTION_CORE_RESULTS_FILE <- file.path(
  LEGACY_GCTA_ROOT, "manuscript_summary_final", "derived", "core_disease_results.tsv"
)
PREDICTION_LOCALIZATION_CACHE <- file.path(
  LEGACY_GCTA_ROOT, "temporal_cumulative_lowrank_common", "common_protein_spectral_cache.rds"
)
PREDICTION_MATCH_LOCALIZATION_PANEL <- FALSE

# ------------------------------------------------------------------
# Localization
# ------------------------------------------------------------------
LOCALIZATION_HISTORICAL_CACHE <- file.path(
  LEGACY_GCTA_ROOT, "temporal_cumulative_lowrank_common", "common_protein_spectral_cache.rds"
)
LOCALIZATION_MATCH_HISTORICAL_PANEL <- FALSE
LOCALIZATION_N_FOLDS <- 5L
LOCALIZATION_FOLD_SEED <- 20260817L
LOCALIZATION_BOOTSTRAP_REPS <- 1000L
LOCALIZATION_MAXIT <- 4000L
LOCALIZATION_K_VALUES <- "5,10,20,30,50,75,100,150,200,300,400,500,750,1000,1500,2000,2500"

# Use package-local phenotype code.  The raw mapping/files are only consulted
# when a phenotype definition explicitly requests them.
LOCALIZATION_PHENOTYPE_FUNCTIONS_FILE <- file.path(
  PACKAGE_ROOT, "workflow", "legacy", "fresh_build", "01_define_temporal_cumulative_traits.R"
)
LOCALIZATION_PHECODEX_MAP <- RAW_PHECODEX_MAP
LOCALIZATION_FIRST_OCCURRENCE_RDS <- RAW_FIRST_OCCURRENCE_RDS
LOCALIZATION_INTEGRATED_SAMPLE_ROOT <- LEGACY_INTEGRATED_SAMPLE_ROOT

SHARED_FOLD_MAP <- file.path(
  INPUT_BUILD_ROOT,
  "06_shared_fold_map",
  "shared_folds_5fold_seed20260817.tsv"
)

# Phenotype-independent full-proteome spectral geometry for the same shared
# five-fold partition. This is a reusable SourceData intermediate used by
# localization and by any prediction fit whose random component is the full
# proteome (for example hybrid k=0).
SHARED_FULL_PROTEOME_FOLD_SPECTRA_ROOT <- file.path(
  INPUT_BUILD_ROOT,
  "07_shared_fold_spectral_geometry",
  "full_proteome_5fold_seed20260817"
)
# Explicit analysis-facing alias. The underlying object is deliberately not
# localization-specific because the geometry is phenotype-independent.
LOCALIZATION_SHARED_FULL_PROTEOME_FOLD_SPECTRA_ROOT <-
  SHARED_FULL_PROTEOME_FOLD_SPECTRA_ROOT

# Disease/training-fold/k-specific spectral geometry for the primary prediction
# hybrid: top-k training-ranked proteins fixed, remaining proteome random.
# This is a persistent SourceData intermediate and is reused on reruns.
PREDICTION_HYBRID_REMAINDER_FOLD_SPECTRA_ROOT <- file.path(
  INPUT_BUILD_ROOT,
  "08_prediction_hybrid_remainder_spectral_geometry",
  "topK_partialR2_5fold_seed20260817"
)

FRESH_BUILD_REQUIRE_TRAITS <- TRUE

# ------------------------------------------------------------------
# PPC architecture
# ------------------------------------------------------------------
PPC_AXES_TWO_RANDOM_MAXIT <- 4000L
PPC_AXES_ADDBACK_MAXIT <- 4000L
PPC_AXES_NLL_TOLERANCE <- 0.01

# ------------------------------------------------------------------
# Temporal primary analyses
# ------------------------------------------------------------------
# Manuscript-primary temporal analysis:
#   full-K trivariate unbounded REML in (C0,C5-C0,C10-C5)
#   -> PDV_0to5, PDV_5to10, late-minus-early delta and one-step unbounded rP.
# Across-disease mean uncertainty is obtained from the matching 50-group
# participant delete-group jackknife. Continuous-time analyses are secondary.
TEMPORAL_CONTINUOUS_BOUNDARIES <- "0,2,4,6,8,10"
TEMPORAL_CONTINUOUS_TIME_CENTER <- 5
TEMPORAL_CONTINUOUS_TIME_SCALE <- 5
TEMPORAL_CONTINUOUS_MAXIT <- 700L
# Trivariate unbounded broad-window optimization. Historical temporal-r inference
# aliases below are retained until that inference layer is renamed separately.
TEMPORAL_TRIVARIATE_UNBOUNDED_MAXIT <- 4000L
# Historical compatibility alias.
TEMPORAL_MODEL_D_MAXIT <- TEMPORAL_TRIVARIATE_UNBOUNDED_MAXIT
TEMPORAL_MODEL_D_INFERENCE_MAXIT <- 2000L
# Historical cumulative/PSD broad-window inference retained for comparison.
TEMPORAL_INFERENCE_MAXIT <- 1200L
# Correlations are summarized only when both interval-specific PDVs exceed
# this threshold; magnitude summaries always use all finite temporal fits.
TEMPORAL_RP_MIN_PDV <- 1e-4
TEMPORAL_COMMON_CACHE <- file.path(
  INPUT_BUILD_ROOT, "04_analysis_geometry", "common_protein_spectral_cache.rds"
)

# >>> REMAINING_RESULTS_REORGANIZATION_20261009 >>>
# ------------------------------------------------------------------
# Canonical manuscript-result organization
# Scientific result first; primary/secondary second.
# ------------------------------------------------------------------

# ------------------------------ LOCALIZATION ------------------------------
LOCALIZATION_FULL_PROTEOME_PRIMARY_ROOT <- file.path(
  LOCALIZATION_PRIMARY_ROOT,
  "01_full_proteome_localization"
)
# Compatibility name used by current localization code/collectors.
LOCALIZATION_BIVARIATE_UNBOUNDED_PRIMARY_ROOT <-
  LOCALIZATION_FULL_PROTEOME_PRIMARY_ROOT

LOCALIZATION_PPC1_ADJUSTED_ROOT <- file.path(
  LOCALIZATION_SECONDARY_ROOT,
  "01_ppc1_adjusted"
)
LOCALIZATION_ALTERNATIVE_RANKINGS_ROOT <- file.path(
  LOCALIZATION_SECONDARY_ROOT,
  "02_alternative_rankings"
)
LOCALIZATION_HISTORICAL_COMPARISONS_ROOT <- file.path(
  LOCALIZATION_SECONDARY_ROOT,
  "03_historical_comparisons"
)

# ------------------------------- PREDICTION -------------------------------
# Current manuscript-primary prediction: full-unbounded REML/BLUP plus the
# selected hybrid top-K-fixed/remainder-random predictor.
PREDICTION_PROTEOME_PRIMARY_ROOT <- file.path(
  PREDICTION_PRIMARY_ROOT,
  "01_proteome_prediction"
)
PREDICTION_HYBRID_PRIMARY_ROOT <- PREDICTION_PROTEOME_PRIMARY_ROOT

# Published sparse-score comparison is also primary.
PREDICTION_SPARSE_SCORE_PRIMARY_ROOT <- file.path(
  PREDICTION_PRIMARY_ROOT,
  "02_sparse_score_comparison"
)
PREDICTION_CZ_PRIMARY_ROOT <- file.path(
  PREDICTION_SPARSE_SCORE_PRIMARY_ROOT,
  "carrasco_zanini"
)

# Secondary prediction analyses.
PREDICTION_UNIVARIATE_RISKSET_ROOT <- file.path(
  PREDICTION_SECONDARY_ROOT,
  "01_univariate_riskset"
)
PREDICTION_CZ_UNIVARIATE_RISKSET_ROOT <- file.path(
  PREDICTION_UNIVARIATE_RISKSET_ROOT,
  "carrasco_zanini"
)
PREDICTION_PPC_ADJUSTMENT_ROOT <- file.path(
  PREDICTION_SECONDARY_ROOT,
  "02_ppc_adjustment"
)
PREDICTION_PTHRESHOLD_ROOT <- file.path(
  PREDICTION_SECONDARY_ROOT,
  "03_marginal_p_thresholding"
)
PREDICTION_LEGACY_BIVARIATE_ROOT <- file.path(
  PREDICTION_SECONDARY_ROOT,
  "04_legacy_bivariate_prediction"
)

# Compatibility name for the older full-proteome bivariate branch. It remains
# available for historical/secondary collectors but is not the current
# manuscript-primary hybrid result.
PREDICTION_BIVARIATE_PRIMARY_ROOT <- PREDICTION_LEGACY_BIVARIATE_ROOT

# ----------------------------- CROSS-MODALITY -----------------------------
# Primary all-disease protein-vs-common-SNP comparison.
CROSS_MODALITY_ALL_DISEASE_PRIMARY_ROOT <- file.path(
  CROSS_MODALITY_PRIMARY_ROOT,
  "01_protein_vs_common_snp_all_diseases"
)
CROSS_MODALITY_ALL_DISEASE_SNP_ROOT <- file.path(
  CROSS_MODALITY_ALL_DISEASE_PRIMARY_ROOT,
  "common_snp_bivariate_unbounded_lowrank_reml"
)
# Compatibility name used by the existing SNP bivariate implementation.
PDV_SNP_BIVARIATE_UNBOUNDED_ROOT <- CROSS_MODALITY_ALL_DISEASE_SNP_ROOT

# Primary matched Nightingale P/G/D/M analysis.
CROSS_MODALITY_NIGHTINGALE_PRIMARY_ROOT <- file.path(
  CROSS_MODALITY_PRIMARY_ROOT,
  "02_nightingale_multimodal"
)

# Secondary cross-modality analyses.
CROSS_MODALITY_CIS_NONCIS_ROOT <- file.path(
  CROSS_MODALITY_SECONDARY_ROOT,
  "01_cis_noncis_decomposition"
)
CROSS_MODALITY_METHOD_SENSITIVITY_ROOT <- file.path(
  CROSS_MODALITY_SECONDARY_ROOT,
  "02_method_sensitivity"
)

# -------------------------------- TEMPORAL --------------------------------
# One manuscript-primary temporal estimator: protein trivariate unbounded
# low-rank REML on (C0, C5-C0, C10-C5), including one-step unbounded rP.
TEMPORAL_PRIMARY_TRIVARIATE_UNBOUNDED_ROOT <- file.path(
  TEMPORAL_PRIMARY_ROOT,
  "01_trivariate_temporal_architecture"
)
TEMPORAL_PRIMARY_TRIVARIATE_UNBOUNDED_PROTEIN_ROOT <- file.path(
  TEMPORAL_PRIMARY_TRIVARIATE_UNBOUNDED_ROOT,
  "protein"
)
# The matching 50-group participant jackknife is part of the same primary
# analysis because it supplies manuscript-reported across-disease uncertainty.
TEMPORAL_PRIMARY_TRIVARIATE_UNBOUNDED_JACKKNIFE_ROOT <- file.path(
  TEMPORAL_PRIMARY_TRIVARIATE_UNBOUNDED_PROTEIN_ROOT,
  "group_jackknife",
  "50groups_seed20261007"
)

# Secondary temporal analyses.
TEMPORAL_SECONDARY_CONTINUOUS_TIME_ROOT <- file.path(
  TEMPORAL_SECONDARY_ROOT,
  "01_continuous_time_remodeling"
)
TEMPORAL_SECONDARY_COMMON_SNP_ROOT <- file.path(
  TEMPORAL_SECONDARY_ROOT,
  "02_common_snp_temporal"
)
TEMPORAL_SECONDARY_COMMON_SNP_TRIVARIATE_UNBOUNDED_ROOT <- file.path(
  TEMPORAL_SECONDARY_COMMON_SNP_ROOT,
  "trivariate_unbounded_lowrank_reml_C0_C5minusC0_C10minusC5"
)
TEMPORAL_SECONDARY_COMMON_SNP_PSD_REFERENCE_ROOT <- file.path(
  TEMPORAL_SECONDARY_COMMON_SNP_ROOT,
  "psd_constrained_trivariate_C0_C5_C10"
)
TEMPORAL_SECONDARY_PSD_REFERENCE_ROOT <- file.path(
  TEMPORAL_SECONDARY_ROOT,
  "03_psd_references"
)
TEMPORAL_SECONDARY_PSD_TRIVARIATE_PROTEIN_ROOT <- file.path(
  TEMPORAL_SECONDARY_PSD_REFERENCE_ROOT,
  "psd_constrained_trivariate_C0_C5_C10",
  "protein"
)
TEMPORAL_SECONDARY_CONTINUOUS_TIME_PSD_REFERENCE_ROOT <- file.path(
  TEMPORAL_SECONDARY_PSD_REFERENCE_ROOT,
  "continuous_time_PSD_reference"
)
TEMPORAL_SECONDARY_LEGACY_ROOT <- file.path(
  TEMPORAL_SECONDARY_ROOT,
  "04_legacy_temporal_estimators"
)

# Historical compatibility aliases used by older scripts.
TEMPORAL_SNP_C_FIT_ROOT <- TEMPORAL_SECONDARY_COMMON_SNP_PSD_REFERENCE_ROOT
TEMPORAL_CONTINUOUS_TIME_ROOT <- TEMPORAL_SECONDARY_CONTINUOUS_TIME_PSD_REFERENCE_ROOT
TEMPORAL_MODEL_D_CONTINUOUS_TIME_ROOT <- TEMPORAL_SECONDARY_CONTINUOUS_TIME_ROOT
TEMPORAL_TRIVARIATE_UNBOUNDED_CONTINUOUS_TIME_ROOT <-
  TEMPORAL_SECONDARY_CONTINUOUS_TIME_ROOT

PREDICTION_PPC_REPRESENTATION_ROOT <- PREDICTION_PPC_ADJUSTMENT_ROOT

# <<< REMAINING_RESULTS_REORGANIZATION_20261009 <<<

if(identical(Sys.getenv("PD_FIGURE_FRESH_ONLY"),"1")) source(file.path(PACKAGE_ROOT,"paper","figures","R","fresh_result_guard.R"))

# Manuscript-facing reporting of the currently running bivariate multimodal fits.
CROSS_MODALITY_NIGHTINGALE_REPORTING_ROOT <- file.path(CROSS_MODALITY_PRIMARY_ROOT, '03_nightingale_bivariate_reporting')
TEMPORAL_INCLUDE_CONTINUOUS_TIME <- FALSE

# Read-through preview overlay; ordinary production runs leave this disabled.
if (identical(Sys.getenv("PROTEINDISEASE_NORMALIZATION_PREVIEW"),"1"))
  source(file.path(Sys.getenv("PD_AUXILIARY_ROOT"), "normalization_rollout_oct17/staging_io.R"),local=FALSE)

# Reviewed normalization release: manuscript rP sources live with the paper outputs.
RP_CORRECTED_REAL_ROOT <- file.path(TEMPORAL_PRIMARY_TRIVARIATE_UNBOUNDED_PROTEIN_ROOT,'bias_corrected_rP')
RP_CORRECTED_SIM_ROOT <- file.path(SIMULATION_PRIMARY_ROOT,'rp_bias_corrected_validation','results')
PREDICTOR_COMPONENT_RECONSTRUCTION_ROOT <- file.path(RESULTS_ROOT,'Temporal','secondary','predictor_component_reconstruction')

# FAST_CROSS_MODALITY_DEFAULT_OCT29
# Canonical joint-genetics default; Fig5b uses one estimator for all 14 bars.
CROSS_MODALITY_GENETICS_JOINT_ESTIMATOR <- "weighted_covariance_moments"
CROSS_MODALITY_PRIMARY_BAR_ENGINE <- "weighted_covariance_moments"
CROSS_MODALITY_FAST_TAU <- 0.01
CROSS_MODALITY_FAST_CODE_ROOT <- file.path(Sys.getenv("CANONICAL_PAPER_ROOT"), "workflow/cross_modality/fast_weighted_bivariate")
CROSS_MODALITY_FAST_OUTPUT_ROOT <- Sys.getenv("CROSS_MODALITY_FAST_OUTPUT_ROOT", unset=file.path(Sys.getenv("PROTEINDISEASE_PAPER_RESULTS_ROOT"), "Cross-modality/primary/fast_weighted_bivariate"))
# END_FAST_CROSS_MODALITY_DEFAULT_OCT29
