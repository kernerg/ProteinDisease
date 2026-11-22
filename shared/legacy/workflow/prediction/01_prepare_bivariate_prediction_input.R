#!/usr/bin/env Rscript
# ============================================================
# Prepare PRIMARY bivariate C0/C10 prediction input
# ============================================================
#
# The primary prediction analysis is deliberately aligned to the primary PDV:
#   * exact common paper cohort;
#   * exact C0 and C10 cumulative disease traits;
#   * exact ordinary fixed-effect design;
#   * full canonical proteome (k=0; P=2,923);
#   * incident contrast C10-C0;
#   * exact age-linear 0-10 y liability multiplier.
#
# The historical direct-incidence baseline disease-free risk-set input remains
# in 01_prepare_prediction_input.R and is now a secondary analysis.

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2L) stop("Usage: Rscript 01_prepare_bivariate_prediction_input.R config.R CODE")
config_file <- normalizePath(args[1]); code <- args[2]
if (!grepl("^[A-Z][0-9][0-9]$",code)) stop("Invalid ICD-10 code: ",code)

e <- new.env(parent=baseenv()); sys.source(config_file,envir=e); cfg <- as.list(e)
need <- function(n) if (is.null(cfg[[n]])) stop("config.R missing ",n) else cfg[[n]]
INPUT_BUILD_ROOT <- need("INPUT_BUILD_ROOT")
DISEASE_TRAIT_ROOT <- need("DISEASE_TRAIT_ROOT")
OUTROOT <- need("PREDICTION_BIVARIATE_PRIMARY_ROOT")
PDV_BIVARIATE_UNBOUNDED_ROOT <- need("PDV_BIVARIATE_UNBOUNDED_ROOT")
SHARED_FOLD_MAP <- need("SHARED_FOLD_MAP")
PRIMARY_INTERVAL <- need("PRIMARY_INTERVAL")
PRIMARY_LIABILITY_MODEL <- need("PRIMARY_LIABILITY_MODEL")
PREDICTION_N_FOLDS <- need("PREDICTION_N_FOLDS")
PREDICTION_FOLD_SEED <- need("PREDICTION_FOLD_SEED")

canonical_file <- file.path(INPUT_BUILD_ROOT,"01_canonical_proteome","X_normalized_unresidualized.rds")
paper_file <- file.path(INPUT_BUILD_ROOT,"03_paper_cohort","paper_cohort_fixed_effects.rds")
fixed_file <- file.path(INPUT_BUILD_ROOT,"03_paper_cohort","fixed_effect_design.tsv.gz")
geometry_file <- file.path(INPUT_BUILD_ROOT,"04_analysis_geometry","geometry.rds")
trait_file <- file.path(DISEASE_TRAIT_ROOT,paste0(code,".rds"))
for (f in c(canonical_file,paper_file,fixed_file,geometry_file,trait_file,SHARED_FOLD_MAP))
  if (!file.exists(f)) stop("Missing primary prediction input: ",f)

X0 <- readRDS(canonical_file)
if (is.null(rownames(X0))) stop("Canonical proteome has no participant row names")
paper <- readRDS(paper_file)
paper_eid <- as.character(paper$eid)
if (length(paper_eid)!=paper$N) stop("Malformed paper cohort object")
if (anyDuplicated(paper_eid)) stop("Duplicate EIDs in paper cohort")

# Use the exact fixed-effect matrix written by the paper-cohort build stage.
cc <- fread(fixed_file,colClasses=list(character="eid"))
if (!"eid" %in% names(cc)) stop("Fixed-effect design lacks eid")
if (anyDuplicated(cc$eid)) stop("Duplicate EIDs in fixed-effect design")
jc <- match(paper_eid,cc$eid)
if (anyNA(jc)) stop("Paper cohort missing from fixed-effect design")
C <- as.matrix(cc[jc,setdiff(names(cc),"eid"),with=FALSE])
storage.mode(C) <- "double"
if (qr(C)$rank != paper$rankC) stop("Fixed-effect rank differs from paper cohort")

# Exact canonical protein rows used by the primary PDV geometry.
jx <- as.integer(paper$row_index)
if (length(jx)!=length(paper_eid) || any(!is.finite(jx))) stop("Invalid canonical row index")
if (!identical(as.character(rownames(X0)[jx]),paper_eid))
  stop("Canonical proteome and paper cohort row order do not match")
protein_column_index <- seq_len(ncol(X0))
protein_names <- colnames(X0)
if (is.null(protein_names) || anyDuplicated(protein_names)) stop("Invalid canonical protein names")
geom <- readRDS(geometry_file)
if (is.null(geom$P) || as.integer(geom$P)!=ncol(X0)) stop("Primary geometry/canonical P mismatch")
if (is.null(geom$raw_trace_mean) || !is.finite(geom$raw_trace_mean) || geom$raw_trace_mean<=0)
  stop("Primary geometry lacks valid raw_trace_mean")
# Primary PDV uses K = M_C X X' M_C / (P * raw_trace_mean), which gives unit
# mean trace in the full paper REML space. Using the same frozen scaling here
# makes the training-fold bivariate model parameterization match the paper model
# (the BLUP itself is invariant to a global kernel rescaling).
kernel_denominator <- ncol(X0) * as.numeric(geom$raw_trace_mean)

# Cumulative disease traits on the exact same common cohort.
d <- readRDS(trait_file)
need_trait <- c("eid","C0","C10")
if (!all(need_trait %in% names(d))) stop("Disease trait object lacks C0/C10")
trait_eid <- as.character(d$eid)
jd <- match(paper_eid,trait_eid)
if (anyNA(jd)) stop("Paper cohort IDs missing from disease trait object")
Y <- cbind(C0=as.numeric(d$C0[jd]),C10=as.numeric(d$C10[jd]))
if (any(!is.finite(Y)) || any(!Y %in% c(0,1))) stop("C0/C10 must be finite binary traits")
if (any(Y[,"C0"] > Y[,"C10"])) stop("Cumulative traits violate C0 <= C10")
y_incident <- as.numeric(Y[,"C10"]-Y[,"C0"])
if (any(!y_incident %in% c(0,1))) stop("C10-C0 is not binary")

# Same explicit fold map used elsewhere in the proteomic analyses.
fm <- fread(SHARED_FOLD_MAP,colClasses=list(character="eid",integer="fold"))
if (!all(c("eid","fold") %in% names(fm))) stop("Shared fold map needs eid/fold")
if (anyDuplicated(fm$eid)) stop("Duplicate EIDs in shared fold map")
jf <- match(paper_eid,fm$eid)
if (anyNA(jf)) stop("Paper cohort IDs missing from shared fold map")
fold <- as.integer(fm$fold[jf])
if (!all(fold %in% seq_len(PREDICTION_N_FOLDS))) stop("Unexpected fold labels")

# Exact bivariate liability multiplier used by the primary PDV analysis.
if (is.null(d$liability_scales)) stop("Disease trait object lacks liability_scales")
sc <- as.data.table(d$liability_scales)
need_sc <- c("interval","liability_model","scale","scale_valid")
if (!all(need_sc %in% names(sc))) stop("Malformed liability scale table")
zz <- sc[as.character(interval)==as.character(PRIMARY_INTERVAL) &
         as.character(liability_model)==as.character(PRIMARY_LIABILITY_MODEL)]
if (nrow(zz)!=1L || !isTRUE(as.logical(zz$scale_valid[1])) ||
    !is.finite(as.numeric(zz$scale[1])) || as.numeric(zz$scale[1])<=0)
  stop("Could not identify one valid primary 0-10 y liability multiplier")
liability_scale <- as.numeric(zz$scale[1])

pdv_file <- file.path(PDV_BIVARIATE_UNBOUNDED_ROOT,"model_fits",code,"bivariate_interval_basis_k00","summary.tsv")

obj <- list(
  code=code,
  k=0L,
  mode="full",
  framework="bivariate_cumulative_C0_C10",
  eid=paper_eid,
  Y_cumulative=Y,
  y_incident=y_incident,
  C=C,
  fold=fold,
  canonical_row_index=jx,
  protein_column_index=protein_column_index,
  protein_names=protein_names,
  kernel_denominator=kernel_denominator,
  kernel_raw_trace_mean=as.numeric(geom$raw_trace_mean),
  liability_scale=liability_scale,
  liability_scale_row=as.data.frame(zz),
  pdv_reference_file=pdv_file,
  input_files=list(
    canonical_X=canonical_file,
    paper_cohort=paper_file,
    fixed_effect_design=fixed_file,
    analysis_geometry=geometry_file,
    disease_traits=trait_file,
    shared_fold_map=SHARED_FOLD_MAP
  ),
  metadata=list(
    n=length(y_incident),
    n_prevalent=sum(Y[,"C0"]==1),
    n_incident=sum(y_incident==1),
    n_C10=sum(Y[,"C10"]==1),
    n_folds=PREDICTION_N_FOLDS,
    fold_seed=PREDICTION_FOLD_SEED,
    P=ncol(X0),
    phenotype_representation="bivariate cumulative C0/C10; prediction target is incident contrast C10-C0",
    cohort_definition="common paper cohort used by primary bivariate PDV; prevalent/early target cases remain in C0 rather than being removed",
    kernel_definition="K = M_C X X' M_C / (P * frozen full-paper raw_trace_mean), matching the unit-trace primary PDV kernel scaling",
    evaluation="pooled held-out partial R2 of C10-C0 versus cross-fitted bivariate protein BLUP after residualizing both on the ordinary fixed effects",
    liability_definition=paste(PRIMARY_INTERVAL,PRIMARY_LIABILITY_MODEL,sep=" / ")
  )
)

outdir <- file.path(OUTROOT,"model_inputs",code)
dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
out <- file.path(outdir,"full_k00.rds")
saveRDS(obj,out,compress=FALSE)
message("Wrote PRIMARY bivariate prediction input: ",out,
        "; N=",length(y_incident),
        "; prevalent=",sum(Y[,"C0"]==1),
        "; incident=",sum(y_incident==1),
        "; P=",ncol(X0))
