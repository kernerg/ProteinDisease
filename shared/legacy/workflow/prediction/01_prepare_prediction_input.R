#!/usr/bin/env Rscript
# ============================================================
# SECONDARY disease adapter for historical direct-risk-set protein prediction
# ============================================================
#
# This script DOES NOT fit a predictor.  It aligns one disease to the exact
# direct 0-10y risk set, covariates, deterministic folds, natural PPC scores,
# and protein rows/columns needed by the generic prediction engine.
#
# Usage:
#   Rscript prediction/01_prepare_prediction_input.R config.R E11 0 full
#   Rscript prediction/01_prepare_prediction_input.R config.R E11 1 residualized
#   Rscript prediction/01_prepare_prediction_input.R config.R E11 1 residualized_plus_ppc
#
# Modes:
#   full                  full unresidualized protein matrix
#   residualized          remove natural PPC1..k from protein random component
#   residualized_plus_ppc same remainder + PPC1..k as unpenalized predictors

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=4L) stop("Usage: Rscript ... config.R CODE k {full|residualized|residualized_plus_ppc}")
config_file <- normalizePath(args[1]); code <- args[2]; k <- as.integer(args[3]); mode <- args[4]
if (!mode %in% c("full","residualized","residualized_plus_ppc")) stop("Unknown mode: ",mode)
if (mode=="full" && k!=0L) stop("full mode requires k=0")
if (mode!="full" && (is.na(k)||k<1L)) stop("Residualized modes require k>=1")

e <- new.env(parent=globalenv()); sys.source(config_file,envir=e)
need <- function(n) if (!exists(n,e,inherits=FALSE)) stop("config.R missing ",n) else get(n,e)
GCTA <- need("GCTA"); UKB <- need("UKB"); INPUT_BUILD_ROOT <- need("INPUT_BUILD_ROOT")
MAX_PPC <- need("MAX_PPC"); if (k>MAX_PPC) stop("k exceeds MAX_PPC")
PREDICTION_OUTROOT <- if (exists("PREDICTION_OUTROOT",envir=e,inherits=FALSE)) get("PREDICTION_OUTROOT",e) else if (exists("RESULTS_ROOT",envir=e,inherits=FALSE)) file.path(get("RESULTS_ROOT",e),"Prediction","primary") else file.path(tempdir(),"Prediction","primary")
PREDICTION_N_FOLDS <- if (exists("PREDICTION_N_FOLDS",envir=e,inherits=FALSE)) get("PREDICTION_N_FOLDS",e) else 5L
PREDICTION_FOLD_SEED <- if (exists("PREDICTION_FOLD_SEED",envir=e,inherits=FALSE)) get("PREDICTION_FOLD_SEED",e) else 20260817L
PREDICTION_COVARIATE_FILE <- if (exists("PREDICTION_COVARIATE_FILE",envir=e,inherits=FALSE)) get("PREDICTION_COVARIATE_FILE",e) else file.path(UKB,"ukb_projects_data/ukb31063.covars.with_genetic_pcs.labs_alcohol.blood_pcs.tsv.gz")
PREDICTION_LOCALIZATION_CACHE <- if (exists("PREDICTION_LOCALIZATION_CACHE",envir=e,inherits=FALSE)) get("PREDICTION_LOCALIZATION_CACHE",e) else file.path(GCTA,"temporal_cumulative_lowrank_common/common_protein_spectral_cache.rds")
PREDICTION_MATCH_LOCALIZATION_PANEL <- if (exists("PREDICTION_MATCH_LOCALIZATION_PANEL",envir=e,inherits=FALSE)) isTRUE(get("PREDICTION_MATCH_LOCALIZATION_PANEL",e)) else TRUE
SHARED_FOLD_MAP <- if (exists("SHARED_FOLD_MAP",envir=e,inherits=FALSE)) get("SHARED_FOLD_MAP",e) else file.path(INPUT_BUILD_ROOT,"06_shared_fold_map",sprintf("shared_folds_%dfold_seed%d.tsv",PREDICTION_N_FOLDS,PREDICTION_FOLD_SEED))

engine <- file.path(dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1]))),"prediction_engine.R")
source(engine)

s1 <- file.path(INPUT_BUILD_ROOT,"01_canonical_proteome")
s2 <- file.path(INPUT_BUILD_ROOT,"02_natural_ppcs")
for (f in c(file.path(s1,"X_normalized_unresidualized.rds"),file.path(s2,"PCA_normalized_unresidualized.rds"))) if (!file.exists(f)) stop("Missing standalone input: ",f)
X <- readRDS(file.path(s1,"X_normalized_unresidualized.rds")); pca <- readRDS(file.path(s2,"PCA_normalized_unresidualized.rds"))
canonical_eid <- as.character(rownames(X)); if (is.null(canonical_eid)) stop("Canonical X has no row names")

# Canonical SourceData risk set; no legacy phenotype/keep dependency.
pheno_file<-file.path(need("DISEASE_TRAIT_ROOT"),paste0(code,".rds"));keep_file<-NA_character_
d<-readRDS(pheno_file);risk<-d$C0==0;kp<-data.table(eid=as.character(d$eid[risk]));y<-as.numeric(d$C10[risk]-d$C0[risk]);stopifnot(all(y%in%c(0,1)))
jx<-match(kp$eid,canonical_eid);stopifnot(!anyNA(jx))
fx<-fread(file.path(INPUT_BUILD_ROOT,"03_paper_cohort/fixed_effect_design.tsv.gz"));jf0<-match(kp$eid,as.character(fx$eid));stopifnot(!anyNA(jf0));cols<-setdiff(names(fx),"eid");C<-as.matrix(fx[jf0,..cols]);storage.mode(C)<-"double"

# Shared fold map and localization protein panel.
# The fold assignment is built ONCE by input_build/06_build_shared_fold_map.R
# and then joined by EID here.  Prediction therefore cannot silently drift
# from the folds used by localization.
if (!file.exists(SHARED_FOLD_MAP))
  stop("Missing shared fold map. Run: bash input_build/run_inputs.sh folds\n",SHARED_FOLD_MAP)
fold_map <- fread(SHARED_FOLD_MAP, colClasses=list(character="eid",integer="fold"))
if (!all(c("eid","fold") %in% names(fold_map))) stop("Shared fold map needs eid and fold columns")
if (anyDuplicated(fold_map$eid)) stop("Duplicate EIDs in shared fold map")
if (!all(fold_map$fold %in% seq_len(PREDICTION_N_FOLDS))) stop("Unexpected fold labels in shared fold map")
jf <- match(kp$eid,fold_map$eid)
if (anyNA(jf)) stop("Risk-set IDs missing from shared fold map")
fold <- fold_map$fold[jf]

# Current primary prediction uses all 2,923 canonical proteins.  The historical
# 2,917-protein localization panel can still be requested explicitly for legacy
# sensitivity work, in which case the historical cache is read only for its
# ordered protein_names vector.
protein_column_index <- seq_len(ncol(X))
protein_names <- colnames(X)
localization_cache_used <- NA_character_
if (PREDICTION_MATCH_LOCALIZATION_PANEL) {
  if (!file.exists(PREDICTION_LOCALIZATION_CACHE))
    stop("Historical localization panel requested but cache is missing: ",PREDICTION_LOCALIZATION_CACHE)
  common <- readRDS(PREDICTION_LOCALIZATION_CACHE)
  if (is.null(common$protein_names)) stop("Localization cache has no protein_names")
  panel <- as.character(common$protein_names)
  protein_column_index <- match(panel,colnames(X))
  if (anyNA(protein_column_index)) stop("Localization panel contains proteins absent from canonical X")
  protein_names <- panel
  localization_cache_used <- normalizePath(PREDICTION_LOCALIZATION_CACHE)
}

# Optional fixed PPC predictors are the FROZEN natural scores; no phenotype is
# used to define them.
Z_fixed <- if (mode=="residualized_plus_ppc") pca$scores[jx,seq_len(k),drop=FALSE] else matrix(numeric(0),nrow=length(jx),ncol=0L)
if (ncol(Z_fixed)) colnames(Z_fixed) <- paste0("PPC",seq_len(k))

obj <- list(
  code=code,k=k,mode=mode,
  framework="univariate_direct_0to10_baseline_disease_free_riskset",
  eid=kp$eid,y=as.numeric(y),C=C,Z_fixed=Z_fixed,fold=fold,
  canonical_row_index=jx,
  protein_column_index=protein_column_index,
  protein_names=protein_names,
  feature_source="standalone_natural",
  input_files=list(canonical_X=file.path(s1,"X_normalized_unresidualized.rds"),natural_pca=file.path(s2,"PCA_normalized_unresidualized.rds")),
  metadata=list(n=length(y),n_cases=sum(y==1),n_controls=sum(y==0),n_folds=PREDICTION_N_FOLDS,fold_seed=PREDICTION_FOLD_SEED,
                phenotype_file=pheno_file,keep_file=keep_file,covariate_file=file.path(INPUT_BUILD_ROOT,"03_paper_cohort/fixed_effect_design.tsv.gz"),
                localization_cache=localization_cache_used,shared_fold_map=SHARED_FOLD_MAP,
                localization_panel_matched=PREDICTION_MATCH_LOCALIZATION_PANEL,
                kernel_definition="K = X X' / P; natural PPC subtraction is defined in the complete canonical protein coordinates, followed by fixed protein-panel selection",
                evaluation="pooled held-out partial R2 after residualizing outcome and score on ordinary covariates only")
)
outdir <- file.path(need("PREDICTION_UNIVARIATE_RISKSET_ROOT"),"model_inputs",code); dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
out <- file.path(outdir,sprintf("%s_k%02d.rds",mode,k)); saveRDS(obj,out,compress=FALSE); message("Wrote prediction input: ",out)
