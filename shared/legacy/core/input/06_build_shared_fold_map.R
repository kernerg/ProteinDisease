#!/usr/bin/env Rscript
# ============================================================
# Build the shared five-fold map used by localization + prediction
# ============================================================
#
# Why this exists
# ---------------
# Historically, localization and prediction both used the same deterministic
# five-fold rule (seed 20260817), but each branch reconstructed the folds on
# its own.  That is reproducible only if the participant vector is identical
# and in the same order.  This script makes the fold assignment an explicit
# input object instead.
#
# Construction
# ------------
# 1. Read the exact historical localization/common cohort (common$eid).
# 2. Reproduce its five folds with the historical rule and seed 20260817.
# 3. Extend the map to any canonical proteomic participants not in that common
#    cohort using the historical prediction rule: seed+1, shuffled IDs, then
#    assign each extra participant to the currently smallest fold.
# 4. Write ONE TSV keyed by eid.  All downstream analyses join by eid.
#
# This preserves the historical fold assignments for the localization cohort
# while making them impossible to drift between analysis branches.
#
# Usage:
#   Rscript input_build/06_build_shared_fold_map.R config.R

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 1L)
  stop("Usage: Rscript input_build/06_build_shared_fold_map.R config.R")

config_file <- normalizePath(args[1])
cfg <- new.env(parent=globalenv())
sys.source(config_file,envir=cfg)
getcfg <- function(name, default=NULL) {
  if (exists(name,cfg,inherits=FALSE)) get(name,cfg) else default
}

INPUT_BUILD_ROOT <- getcfg("INPUT_BUILD_ROOT")
HIST_CACHE <- getcfg("LOCALIZATION_HISTORICAL_CACHE", getcfg("PREDICTION_LOCALIZATION_CACHE",""))
N_FOLDS <- as.integer(getcfg("PREDICTION_N_FOLDS",5L))
FOLD_SEED <- as.integer(getcfg("PREDICTION_FOLD_SEED",20260817L))
OUTFILE <- getcfg("SHARED_FOLD_MAP", file.path(
  INPUT_BUILD_ROOT,"06_shared_fold_map",
  sprintf("shared_folds_%dfold_seed%d.tsv",N_FOLDS,FOLD_SEED)
))

if (is.null(INPUT_BUILD_ROOT) || !nzchar(INPUT_BUILD_ROOT))
  stop("config.R missing INPUT_BUILD_ROOT")
if (!file.exists(HIST_CACHE))
  stop("Historical localization/common cache not found: ",HIST_CACHE)

canonical_samples_file <- file.path(INPUT_BUILD_ROOT,"01_canonical_proteome","samples.tsv")
if (!file.exists(canonical_samples_file))
  stop("Missing canonical sample list. Build Stage 1 first: ", canonical_samples_file)

common <- readRDS(HIST_CACHE)
if (is.null(common$eid)) stop("Historical localization cache has no common$eid")
base_ids <- as.character(common$eid)
if (anyDuplicated(base_ids)) stop("Duplicate EIDs in historical localization cohort")

canonical_samples <- fread(canonical_samples_file, colClasses="character")
if (!"IID" %in% names(canonical_samples))
  stop("Canonical sample table must contain IID")
canonical_ids <- as.character(canonical_samples$IID)
if (!length(canonical_ids) || anyNA(canonical_ids) || anyDuplicated(canonical_ids))
  stop("Canonical sample table must contain unique non-missing participant IDs")
if (!all(base_ids %in% canonical_ids))
  stop("Historical localization cohort contains participants absent from the canonical proteome")

# Historical localization fold rule.
set.seed(FOLD_SEED)
ord <- sample(seq_along(base_ids),length(base_ids),replace=FALSE)
base_fold <- integer(length(base_ids))
base_fold[ord] <- rep(seq_len(N_FOLDS),length.out=length(base_ids))
fold_map <- data.table(
  eid=base_ids,
  fold=base_fold,
  fold_source="historical_localization_common"
)

# Historical prediction extension rule for additional canonical participants.
extra_ids <- setdiff(canonical_ids,base_ids)
if (length(extra_ids)) {
  set.seed(FOLD_SEED+1L)
  extra_ids <- sample(sort(extra_ids),length(extra_ids),replace=FALSE)
  counts <- tabulate(fold_map$fold,nbins=N_FOLDS)
  extra_fold <- integer(length(extra_ids))
  for (ii in seq_along(extra_ids)) {
    f <- which.min(counts)
    extra_fold[ii] <- f
    counts[f] <- counts[f]+1L
  }
  fold_map <- rbind(
    fold_map,
    data.table(eid=extra_ids,fold=extra_fold,fold_source="canonical_extension")
  )
}

if (anyDuplicated(fold_map$eid)) stop("Internal error: duplicate EIDs in fold map")
if (!all(fold_map$fold %in% seq_len(N_FOLDS))) stop("Internal error: invalid fold labels")
if (!all(base_ids %in% fold_map$eid)) stop("Internal error: base cohort missing from fold map")

# Hard identity check: reconstruct historical base folds and verify exact match.
j <- match(base_ids,fold_map$eid)
if (!identical(as.integer(fold_map$fold[j]),as.integer(base_fold)))
  stop("Shared fold map does not reproduce historical localization folds")

dir.create(dirname(OUTFILE),recursive=TRUE,showWarnings=FALSE)
setorder(fold_map,eid)
fwrite(fold_map,OUTFILE,sep="\t")

manifest <- data.table(
  n_folds=N_FOLDS,
  fold_seed=FOLD_SEED,
  n_historical_common=length(base_ids),
  n_canonical=length(canonical_ids),
  n_extra=length(extra_ids),
  historical_cache=normalizePath(HIST_CACHE),
  canonical_samples=normalizePath(canonical_samples_file),
  fold_map=normalizePath(OUTFILE,mustWork=FALSE)
)
fwrite(manifest,file.path(dirname(OUTFILE),"manifest.tsv"),sep="\t")

cat(OUTFILE,"\n")
