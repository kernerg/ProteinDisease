#!/usr/bin/env Rscript
# ============================================================
# Build a localization-compatible common protein cache
# from the standalone protein/PPC inputs
# ============================================================
#
# This script exists so the localization analysis does not have to depend on
# a precomputed historical protein eigensystem.
#
# It reconstructs:
#   canonical normalized proteins
#       -> remove natural PPC1..k in original protein coordinates
#       -> restrict to the common paper cohort
#       -> optionally restrict to the historical 2,917-protein panel
#       -> project off the same fixed effects
#       -> eigendecompose K = X X' / P
#
# The output has the same fields expected by the attached historical
# Protein_localization implementation.
#
# Usage:
#   Rscript localization/00_prepare_standalone_cache.R config.R 1
#
# k=0 is the primary manuscript representation (all canonical proteins).
# k>0 representations are secondary PPC-removal sensitivities.

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L)
  stop("Usage: Rscript localization/00_prepare_standalone_cache.R config.R k")

config_file <- normalizePath(args[1])
k <- as.integer(args[2])
if (is.na(k) || k < 0L) stop("k must be a non-negative integer")

cfg <- new.env(parent=globalenv())
sys.source(config_file,envir=cfg)
getcfg <- function(name, default=NULL) {
  if (exists(name,cfg,inherits=FALSE)) get(name,cfg) else default
}

INPUT_BUILD_ROOT <- getcfg("INPUT_BUILD_ROOT")
if (is.null(INPUT_BUILD_ROOT)) stop("config.R missing INPUT_BUILD_ROOT")
LOCALIZATION_OUTROOT <- Sys.getenv(
  "PROTEINDISEASE_PAPER_LOCALIZATION_OUTROOT",
  unset = getcfg(
    "LOCALIZATION_OUTROOT",
    getcfg("LOCALIZATION_PRIMARY_ROOT", file.path(getcfg("RESULTS_ROOT"),"Localization","primary"))
  )
)
MATCH_HISTORICAL_PANEL <- isTRUE(getcfg("LOCALIZATION_MATCH_HISTORICAL_PANEL",TRUE))
HISTORICAL_CACHE <- getcfg("LOCALIZATION_HISTORICAL_CACHE",getcfg("PREDICTION_LOCALIZATION_CACHE",""))

s1 <- file.path(INPUT_BUILD_ROOT,"01_canonical_proteome")
s2 <- file.path(INPUT_BUILD_ROOT,"02_natural_ppcs")
s3 <- file.path(INPUT_BUILD_ROOT,"03_paper_cohort")
need <- c(
  file.path(s1,"X_normalized_unresidualized.rds"),
  file.path(s2,"PCA_normalized_unresidualized.rds"),
  file.path(s3,"paper_cohort_fixed_effects.rds")
)
missing <- need[!file.exists(need)]
if (length(missing)) stop(
  "Missing standalone inputs. Run input_build/run_inputs.sh first:\n",
  paste(missing,collapse="\n")
)

outdir <- file.path(
  LOCALIZATION_OUTROOT,
  "_standalone_common",
  sprintf("remove_PPC1_to_%02d",k)
)
dir.create(outdir,recursive=TRUE,showWarnings=FALSE)

matrix_file <- file.path(outdir,"protein_matrix.rds")
cache_file <- file.path(outdir,"common_localization_cache.rds")
# Reuse only a complete cache with unchanged source objects and settings.
reuse_file <- file.path(outdir,"reuse_manifest.rds")
source_files <- c(need, if (MATCH_HISTORICAL_PANEL) HISTORICAL_CACHE)
source_hashes <- tools::md5sum(source_files)
if (anyNA(source_hashes)) stop("Cannot hash localization source inputs")
cache_key <- list(k=k, match_historical_panel=MATCH_HISTORICAL_PANEL,
                  source_hashes=source_hashes)
if (file.exists(reuse_file) && file.exists(cache_file) && file.exists(matrix_file)) {
  if (!identical(readRDS(reuse_file),cache_key))
    stop("Existing localization cache has different source inputs; use a new output root")
  message("Reusing verified standalone localization cache: ",cache_file)
  cat(cache_file,"\n",sep="")
  quit(status=0L)
}

X <- readRDS(need[1])
pca <- readRDS(need[2])
paper <- readRDS(need[3])
if (k > ncol(X)) stop("k exceeds number of proteins")

if (!identical(colnames(X),rownames(pca$loadings)))
  stop("Protein order differs between canonical X and natural PPC loadings")

# Exact natural-PPC subtraction used by the standalone pipeline.
Xk <- if (k == 0L) {
  X
} else {
  X - pca$scores[,seq_len(k),drop=FALSE] %*%
      t(pca$loadings[,seq_len(k),drop=FALSE])
}

# Common paper participants in the exact order used by the fixed-effect QR.
Xk <- Xk[paper$row_index,,drop=FALSE]
if (!identical(as.character(rownames(Xk)),as.character(paper$eid)))
  stop("Participant alignment failed")

# Optional historical 2,917-protein panel restriction is retained only for
# explicit legacy sensitivity work.  Current primary analyses use all 2,923
# canonical proteins.
panel_source <- NA_character_
if (MATCH_HISTORICAL_PANEL) {
  if (!nzchar(HISTORICAL_CACHE) || !file.exists(HISTORICAL_CACHE))
    stop("LOCALIZATION_MATCH_HISTORICAL_PANEL=TRUE but historical cache is unavailable")
  old <- readRDS(HISTORICAL_CACHE)
  if (is.null(old$protein_names)) stop("Historical cache has no protein_names")
  j <- match(as.character(old$protein_names),colnames(Xk))
  if (anyNA(j)) stop("Historical localization panel contains proteins absent from canonical X")
  Xk <- Xk[,j,drop=FALSE]
  colnames(Xk) <- as.character(old$protein_names)
  panel_source <- normalizePath(HISTORICAL_CACHE)
}

storage.mode(Xk) <- "double"
Xk[!is.finite(Xk)] <- 0
N <- nrow(Xk)
P <- ncol(Xk)
n_eff <- N - paper$rankC

# The historical localization kernel is K = M_C X X' M_C / P.
Xres <- qr.resid(paper$qrC,Xk)
G <- crossprod(Xres)
G <- (G+t(G))/2
ee <- eigen(G,symmetric=TRUE)
tol <- max(ee$values,0) * max(dim(Xres)) * .Machine$double.eps
use <- is.finite(ee$values) & ee$values > tol
if (!any(use)) stop("Residualized protein matrix has zero rank")
d <- ee$values[use]
V <- ee$vectors[,use,drop=FALSE]
s <- sqrt(d)
U <- Xres %*% sweep(V,2L,s,"/")
lambda <- d/P
rankX <- length(d)
n_perp <- n_eff-rankX
if (n_perp < 0L) stop("Negative n_perp")
if (max(abs(crossprod(U)-diag(rankX))) > 1e-5)
  stop("U is not orthonormal")

saveRDS(Xk,matrix_file,compress=FALSE)

common <- list(
  eid=as.character(paper$eid),
  N=N,
  P=P,
  qrC=paper$qrC,
  n_eff=n_eff,
  U=U,
  lambda=lambda,
  rankX=rankX,
  n_perp=n_perp,
  protein_names=colnames(Xk),
  protein_matrix=matrix_file,
  source_files=list(protein_matrix=matrix_file),
  localization_input_definition=paste0(
    "standalone natural proteome; remove PPC1..PPC",k,
    "; common paper cohort; ",
    if (MATCH_HISTORICAL_PANEL) "historical ordered localization protein panel" else "all canonical proteins"
  ),
  historical_panel_source=panel_source
)
saveRDS(common,cache_file,compress=FALSE)

fwrite(
  data.table(
    k=k,N=N,P=P,rankX=rankX,n_eff=n_eff,n_perp=n_perp,
    historical_panel=MATCH_HISTORICAL_PANEL,
    protein_matrix=matrix_file,
    cache_file=cache_file,
    panel_source=panel_source
  ),
  file.path(outdir,"manifest.tsv"),
  sep="\t"
)

saveRDS(cache_key,reuse_file)
cat(cache_file,"\n",sep="")
