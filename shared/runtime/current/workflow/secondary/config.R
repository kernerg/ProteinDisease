# ============================================================
# ProteinDisease_Paper — secondary and cross-modality configuration
# ============================================================
# This file is internal.  User-facing execution goes through the package-level
# run_pipeline_step_by_step.sh.

`%||%` <- function(x,y) if (is.null(x) || !length(x) || is.na(x[1])) y else x
PACKAGE_ROOT <- normalizePath(file.path(dirname(sys.frame(1)$ofile %||% '.'), '..', '..'), mustWork=FALSE)
if (nzchar(Sys.getenv('PROTEINDISEASE_PAPER_PACKAGE_ROOT'))) {
  PACKAGE_ROOT <- normalizePath(Sys.getenv('PROTEINDISEASE_PAPER_PACKAGE_ROOT'))
}
source(file.path(PACKAGE_ROOT, 'config.R'), local=TRUE)

ANNEX_DIR <- file.path(PACKAGE_ROOT, "workflow", "secondary")
ANNEX_ROOT <- RESULTS_ROOT

# ------------------------------------------------------------------
# Raw / upstream resources
# ------------------------------------------------------------------
ANNEX_EXTENDED_COVARIATES <- file.path(
  RAW_DATA_ROOT, 'ukb', 'covariates', 'ukb31063.covars.extended_PPC.tsv.gz'
)
ANNEX_EXTENDED_COVARIATE_BLOCKS <- file.path(
  RAW_DATA_ROOT, 'ukb', 'covariates', 'ukb31063.covars.extended_PPC.blocks.tsv'
)
ANNEX_EXTENDED_COVARIATE_QC <- file.path(
  RAW_DATA_ROOT, 'ukb', 'covariates', 'ukb31063.covars.extended_PPC.QC.tsv'
)
ANNEX_FIRST_OCCURRENCE_RDS <- RAW_FIRST_OCCURRENCE_RDS
ANNEX_PRIMARY_COVARIATES <- RAW_PRIMARY_COVARIATES
ANNEX_FIXED_EFFECT_COVARIATE_FILE <- ANNEX_PRIMARY_COVARIATES

# These genetic resources remain explicit legacy/upstream dependencies until
# the genetics/GCTA source-data migration is audited.
ANNEX_SNP_GRM <- file.path(
  LEGACY_GCTA_ROOT, 'global_proteomics_whiteBritish', 'grm',
  'grm_snp.global_proteomics_whiteBritish'
)
ANNEX_HM3_PGEN_DIR <- file.path(Sys.getenv("PD_AUXILIARY_RESULTS_ROOT"), "ukb_imputed_v3_hm3")
ANNEX_PLINK2 <- file.path(Sys.getenv("PD_AUXILIARY_ROOT"), "SOFTWARES/plink2/plink2")
ANNEX_GMT <- file.path(Sys.getenv("PD_AUXILIARY_ROOT"), "GENE_SETS/stage2_selected_gene_sets.full_proteome_overlap.symbols.gmt")

# ------------------------------------------------------------------
# Nightingale source/intermediate resources
# ------------------------------------------------------------------
ANNEX_NMR_RAW_FILE <- Sys.getenv(
  'ANNEX_NMR_RAW_FILE',
  unset=file.path(RAW_DATA_ROOT, 'ukb', 'metabolomics', 'ukb31063.45945.20210313.csv')
)
ANNEX_NMR_ALGORITHM_VERSION <- 3L
ANNEX_NMR_UKBNMR_RDS <- Sys.getenv(
  'ANNEX_NMR_UKBNMR_RDS',
  unset=file.path(INTERMEDIATE_DATA_ROOT, 'metabolomics', 'ukbnmr_v3_all_available.rds')
)
ANNEX_NMR_EXPECTED_BIOMARKERS <- 168L
ANNEX_NMR_PREPROCESSED_FILE <- Sys.getenv(
  'ANNEX_NMR_PREPROCESSED_FILE',
  unset=file.path(INTERMEDIATE_DATA_ROOT, 'metabolomics', 'nightingale_baseline_nonratio_168.olink.tsv.gz')
)
ANNEX_NMR_OUTLIER_SD <- 4
ANNEX_NMR_MIN_HISTORY_COUNT <- 50L
ANNEX_NMR_BASELINE_WASHOUT_DAYS <- 183L

# ------------------------------------------------------------------
# Common GCTA conventions
# ------------------------------------------------------------------
# Ordinary fixed effects come from canonical/fixed_effects.R, sourced by config.R.
ANNEX_QUANT_COVARS <- CANONICAL_QUANTITATIVE_COVARIATES
ANNEX_CAT_COVARS <- CANONICAL_CATEGORICAL_COVARIATES
ANNEX_PRIMARY_FIXED_EFFECTS <- CANONICAL_FIXED_EFFECT_COVARIATES
ANNEX_GRM_BLOCK_ROWS <- 192L
ANNEX_GCTA_THREADS <- 4L
ANNEX_GCTA_MAXIT <- 100L

# ------------------------------------------------------------------
# PPC secondary: physiology, genetics, GWAS, PPC1 biology
# ------------------------------------------------------------------
ANNEX_PPC_ROOT <- PPC_SECONDARY_ROOT
ANNEX_PPC_H2_ROOT <- file.path(ANNEX_PPC_ROOT, 'snp_heritability')
ANNEX_PPC_GWAS_ROOT <- file.path(ANNEX_PPC_ROOT, 'gwas')
ANNEX_PPC_COVARIATE_ROOT <- file.path(ANNEX_PPC_ROOT, 'covariate_architecture')
ANNEX_PPC1_BIOLOGY_ROOT <- file.path(ANNEX_PPC_ROOT, 'ppc1_biology')
ANNEX_PPC_GWAS_P_THRESHOLD <- 5e-8
ANNEX_PPC_GWAS_LOCUS_WINDOW <- 500000L

# ------------------------------------------------------------------
# PDV secondary: alternative scale, conventional direct-incidence GCTA,
# fixed-effect sensitivities
# ------------------------------------------------------------------
ANNEX_PDV_ROBUSTNESS_ROOT <- PDV_SECONDARY_ROOT
ANNEX_PROTEIN_GRM <- file.path(GCTA_INPUT_ROOT, 'protein_grm', 'protein_full')
ANNEX_GCTA_COMMON_ROOT <- file.path(GCTA_INPUT_ROOT, 'covariates')
ANNEX_FIXED_EFFECT_MODELS <- list(
  primary = ANNEX_PRIMARY_FIXED_EFFECTS,
  no_smoking_alcohol = c('AGE','BMI',paste0('BLOOD_PC',1:5),'SEX'),
  demographic = c('AGE','BMI','SEX')
)
ANNEX_RELATED_ICD_WASHOUT_DAYS <- 183L
ANNEX_RELATED_ICD_MIN_N <- 20L
ANNEX_RELATED_ICD_MAX_P <- 0.001
ANNEX_RELATED_ICD_MIN_OR <- c(5,10)

# ------------------------------------------------------------------
# Localization and prediction secondary method comparisons
# ------------------------------------------------------------------
ANNEX_LOCALIZATION_ROOT <- file.path(LOCALIZATION_SECONDARY_ROOT, "method_comparison")
ANNEX_LOCALIZATION_COLLECTION_ROOT <- file.path(LOCALIZATION_SECONDARY_ROOT, "summary")
ANNEX_LOCALIZATION_VS_PDV_ROOT <- file.path(LOCALIZATION_SECONDARY_ROOT, "localization_vs_pdv")
ANNEX_PTHRESHOLD_ROOT <- file.path(PREDICTION_SECONDARY_ROOT, 'pthreshold')
ANNEX_PTHRESHOLD_SUMMARY_ROOT <- file.path(ANNEX_PTHRESHOLD_ROOT, 'summary')
ANNEX_LOCALIZATION_CLUSTER_LINKAGE <- 'average'
ANNEX_LOCALIZATION_CLUSTER_CORR <- 0.1
ANNEX_LOCALIZATION_ENET_ALPHA_GRID <- '0,0.025,0.05,0.1,0.2,0.35,0.5,0.7,0.9'
ANNEX_PTHRESHOLDS <- c(1e-4,1e-3,0.005,0.01,0.05,0.1,1)

# ------------------------------------------------------------------
# Cross-modality PRIMARY: one common Nightingale cohort, direct 0-10 y
# disease-specific baseline risk set, univariate GCTA.  The eight fitted model
# specifications below generate the exact 14 bars used for Figure 4.
# ------------------------------------------------------------------
ANNEX_NMR_ROOT <- CROSS_MODALITY_NIGHTINGALE_PRIMARY_ROOT
ANNEX_NMR_PROCESSED_ROOT <- file.path(
  INTERMEDIATE_DATA_ROOT, 'cross_modality', 'nightingale', 'processed'
)
ANNEX_NMR_GRM_ROOT <- file.path(
  INTERMEDIATE_DATA_ROOT, 'cross_modality', 'nightingale', 'grms'
)
ANNEX_NMR_GCTA_ROOT <- file.path(ANNEX_NMR_ROOT, 'gcta')
ANNEX_NMR_SUMMARY_ROOT <- file.path(ANNEX_NMR_ROOT, 'summary')
# Paper-primary unconstrained analogue.  This uses the same disease-specific
# baseline risk sets and GRMs as the established GCTA branch but passes
# --reml-no-constrain so near-zero modality components are not truncated at 0.
ANNEX_NMR_GCTA_UNCONSTRAINED_ROOT <- file.path(ANNEX_NMR_ROOT, 'gcta_unconstrained')
ANNEX_NMR_UNCONSTRAINED_SUMMARY_ROOT <- file.path(ANNEX_NMR_ROOT, 'summary_unconstrained')
ANNEX_GCTA_UNCONSTRAINED_MAXIT <- 500L
ANNEX_NMR_MODELS <- c(
  'protein','snp','icd','metabolomics',
  'protein_snp','protein_icd','protein_metabolomics',
  'protein_metabolomics_snp_icd'
)


# ------------------------------------------------------------------
# Cross-modality bivariate low-rank REML analogue
# ------------------------------------------------------------------
# Same four modality kernels and same eight model specifications as the
# Nightingale GCTA branch, but the phenotype is the manuscript-consistent
# cumulative C0/C10 bivariate model on the complete common Nightingale cohort.
# Each jointly fitted modality receives its own 2x2 random-effect covariance.
ANNEX_NMR_LOWRANK_ROOT <- file.path(CROSS_MODALITY_METHOD_SENSITIVITY_ROOT, 'nightingale_bivariate_lowrank')
ANNEX_NMR_LOWRANK_INPUT_ROOT <- file.path(
  INTERMEDIATE_DATA_ROOT, 'cross_modality', 'nightingale', 'bivariate_lowrank_inputs'
)
ANNEX_NMR_LOWRANK_COMMON_FILE <- file.path(ANNEX_NMR_LOWRANK_INPUT_ROOT, 'common_bivariate_cohort.rds')
ANNEX_NMR_LOWRANK_DISEASE_INPUT_ROOT <- file.path(ANNEX_NMR_LOWRANK_INPUT_ROOT, 'diseases')
ANNEX_NMR_LOWRANK_GEOMETRY_ROOT <- file.path(
  INTERMEDIATE_DATA_ROOT, 'cross_modality', 'nightingale', 'bivariate_lowrank_geometry'
)
ANNEX_NMR_LOWRANK_MODEL_GEOMETRY_ROOT <- file.path(ANNEX_NMR_LOWRANK_GEOMETRY_ROOT, 'models')
ANNEX_NMR_LOWRANK_PROJECTION_ROOT <- file.path(ANNEX_NMR_LOWRANK_GEOMETRY_ROOT, 'disease_projections')
ANNEX_NMR_LOWRANK_GEOMETRY_DONE <- file.path(ANNEX_NMR_LOWRANK_GEOMETRY_ROOT, '_SUCCESS.tsv')
ANNEX_NMR_LOWRANK_FIT_ROOT <- file.path(ANNEX_NMR_LOWRANK_ROOT, 'fits')
ANNEX_NMR_LOWRANK_SUMMARY_ROOT <- file.path(ANNEX_NMR_LOWRANK_ROOT, 'summary')
ANNEX_NMR_LOWRANK_MODELS <- ANNEX_NMR_MODELS
ANNEX_NMR_LOWRANK_MAXIT <- 1000L
ANNEX_NMR_LOWRANK_ARRAY_CONCURRENCY <- 10L
ANNEX_NMR_LOWRANK_EIGEN_REL_TOL <- 1e-10
ANNEX_NMR_LOWRANK_SNP_EIGEN_TOLERANCE <- 0
ANNEX_NMR_LOWRANK_MAX_DISCARDED_TRACE <- 1e-8
ANNEX_NMR_LOWRANK_TRACE_TOL <- 1e-7
ANNEX_NMR_LOWRANK_SNP_PROJECTION_BLOCK_ROWS <- 512L

# ------------------------------------------------------------------
# Cross-modality bivariate Model-D analogue
# ------------------------------------------------------------------
# Reuses the exact common cohort and spectral geometry above, but transforms
# (C0,C10) -> (D0_10,C0) and allows every modality-specific 2x2 covariance to
# be arbitrary symmetric.  Only the residual and complete multi-kernel
# covariance are constrained positive definite.
ANNEX_NMR_MODELD_ROOT <- file.path(CROSS_MODALITY_METHOD_SENSITIVITY_ROOT, 'nightingale_bivariate_modelD')
ANNEX_NMR_MODELD_FIT_ROOT <- file.path(ANNEX_NMR_MODELD_ROOT, 'fits')
ANNEX_NMR_MODELD_SUMMARY_ROOT <- file.path(ANNEX_NMR_MODELD_ROOT, 'summary')
ANNEX_NMR_MODELD_MODELS <- ANNEX_NMR_LOWRANK_MODELS
ANNEX_NMR_MODELD_MAXIT <- 1000L
ANNEX_NMR_MODELD_ARRAY_CONCURRENCY <- 4L
ANNEX_NMR_MODELD_TOTAL_PD_FLOOR <- 1e-10
ANNEX_NMR_MODELD_BK_REL_TOL <- 1e-10


# ------------------------------------------------------------------
# Cross-modality bivariate multi-kernel Model D (unconstrained)
# ------------------------------------------------------------------
# Reuses the exact C0/C10 Nightingale inputs and low-rank geometry above, but
# fits in the determinant-one interval basis (D0_10,C0).  Each modality
# covariance is arbitrary symmetric; only the residual and total covariance
# are constrained positive definite.
ANNEX_NMR_LOWRANK_MODELD_ROOT <- file.path(CROSS_MODALITY_PRIMARY_ROOT, 'nightingale_bivariate_lowrank_modelD')
ANNEX_NMR_LOWRANK_MODELD_FIT_ROOT <- file.path(ANNEX_NMR_LOWRANK_MODELD_ROOT, 'fits')
ANNEX_NMR_LOWRANK_MODELD_SUMMARY_ROOT <- file.path(ANNEX_NMR_LOWRANK_MODELD_ROOT, 'summary')
ANNEX_NMR_LOWRANK_MODELD_MAXIT <- 800L
ANNEX_NMR_LOWRANK_MODELD_ARRAY_CONCURRENCY <- 5L

# ------------------------------------------------------------------
# Temporal SECONDARY: common-SNP temporal correlation
# ------------------------------------------------------------------
# The common-SNP analysis now uses the same cumulative C0/C5/C10 spectral
# trivariate REML engine as the primary protein analysis.  The SNP GRM is
# effectively full rank; its eigendecomposition is therefore a computational
# transform, not a dimension-reduction approximation.
ANNEX_TEMPORAL_ROOT <- file.path(TEMPORAL_SECONDARY_ROOT, 'common_snp')
ANNEX_TEMPORAL_SNP_ROOT <- file.path(ANNEX_TEMPORAL_ROOT, 'fullrank_trivariate_reml')
ANNEX_TEMPORAL_SNP_CACHE_ROOT <- file.path(
  INTERMEDIATE_DATA_ROOT, 'genetics', 'temporal_common_snp_fullrank'
)
ANNEX_TEMPORAL_SNP_CACHE <- file.path(
  ANNEX_TEMPORAL_SNP_CACHE_ROOT, 'common_snp_fullrank_spectral_cache.rds'
)
ANNEX_TEMPORAL_SNP_CACHE_DONE <- file.path(
  ANNEX_TEMPORAL_SNP_CACHE_ROOT, '_CACHE_SUCCESS.tsv'
)
ANNEX_TEMPORAL_SNP_MODEL_INPUT_ROOT <- file.path(
  ANNEX_TEMPORAL_SNP_CACHE_ROOT, 'model_inputs'
)
ANNEX_TEMPORAL_SNP_INPUT_DONE <- file.path(
  ANNEX_TEMPORAL_SNP_MODEL_INPUT_ROOT, '_SUCCESS.tsv'
)
ANNEX_TEMPORAL_SNP_PROJECTION_BLOCK_ROWS <- 512L
ANNEX_TEMPORAL_SNP_EIGEN_TOLERANCE <- 0
ANNEX_TEMPORAL_SNP_MAX_DISCARDED_TRACE_FRACTION <- 1e-8
ANNEX_TEMPORAL_SNP_MAX_TRACE_DEVIATION <- 1e-7
ANNEX_TEMPORAL_SNP_ARRAY_CONCURRENCY <- 20L

# ------------------------------------------------------------------
# Shared collection / figure staging
# ------------------------------------------------------------------
ANNEX_PPC_FIGURE_ROOT <- file.path(PPC_SECONDARY_ROOT, 'figures')
ANNEX_PDV_FIGURE_ROOT <- file.path(PDV_SECONDARY_ROOT, 'figures')
ANNEX_LOCPRED_FIGURE_ROOT <- file.path(LOCALIZATION_SECONDARY_ROOT, 'figures')
ANNEX_CROSS_MODALITY_FIGURE_ROOT <- file.path(CROSS_MODALITY_PRIMARY_ROOT, 'figures')
ANNEX_TEMPORAL_FIGURE_ROOT <- file.path(TEMPORAL_SECONDARY_ROOT, 'figures')
ANNEX_COLLECTION_ROOT <- file.path(COLLECTION_ROOT, 'secondary_status')
