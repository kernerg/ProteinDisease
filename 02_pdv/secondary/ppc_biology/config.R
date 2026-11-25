# Source this after tools/configure.sh; all output goes to the results root.
source(file.path(Sys.getenv('CANONICAL_PAPER_ROOT'),'config.R'),local=TRUE)
ANNEX_DIR <- file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'02_pdv/secondary/ppc_biology')
ANNEX_ROOT <- Sys.getenv('PD_RUN_ROOT')
ANNEX_PPC_ROOT <- file.path(ANNEX_ROOT,'02_pdv/secondary/ppc_biology')
ANNEX_PPC_H2_ROOT <- file.path(ANNEX_PPC_ROOT,'snp_heritability')
ANNEX_PPC_GWAS_ROOT <- file.path(ANNEX_PPC_ROOT,'gwas')
ANNEX_PPC_COVARIATE_ROOT <- file.path(ANNEX_PPC_ROOT,'covariate_architecture')
ANNEX_PPC1_BIOLOGY_ROOT <- file.path(ANNEX_PPC_ROOT,'ppc1_biology')
ANNEX_EXTENDED_COVARIATES <- file.path(RAW_DATA_ROOT,'ukb/covariates/ukb31063.covars.extended_PPC.tsv.gz')
ANNEX_EXTENDED_COVARIATE_BLOCKS <- file.path(RAW_DATA_ROOT,'ukb/covariates/ukb31063.covars.extended_PPC.blocks.tsv')
ANNEX_EXTENDED_COVARIATE_QC <- file.path(RAW_DATA_ROOT,'ukb/covariates/ukb31063.covars.extended_PPC.QC.tsv')
ANNEX_FIRST_OCCURRENCE_RDS <- RAW_FIRST_OCCURRENCE_RDS
ANNEX_PRIMARY_COVARIATES <- RAW_PRIMARY_COVARIATES
ANNEX_FIXED_EFFECT_COVARIATE_FILE <- ANNEX_PRIMARY_COVARIATES
ANNEX_SNP_GRM <- file.path(INTERMEDIATE_DATA_ROOT,'genetics/snp_grm/grm_snp.global_proteomics_whiteBritish')
ANNEX_HM3_PGEN_DIR <- file.path(RAW_DATA_ROOT,'ukb/genetics/hm3')
ANNEX_PLINK2 <- Sys.getenv('PLINK2',unset=Sys.which('plink2'))
ANNEX_QUANT_COVARS <- CANONICAL_QUANTITATIVE_COVARIATES
ANNEX_CAT_COVARS <- CANONICAL_CATEGORICAL_COVARIATES
ANNEX_PRIMARY_FIXED_EFFECTS <- CANONICAL_FIXED_EFFECT_COVARIATES
ANNEX_GRM_BLOCK_ROWS <- 192L
ANNEX_GCTA_THREADS <- 4L
ANNEX_GCTA_MAXIT <- 100L
ANNEX_PPC_GWAS_P_THRESHOLD <- 5e-8
ANNEX_PPC_GWAS_LOCUS_WINDOW <- 500000L

# Optional diagnostic figures remain in the organized results tree.
ANNEX_PPC_FIGURE_ROOT <- file.path(ANNEX_PPC_ROOT,"figures")
