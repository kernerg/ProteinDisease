#!/usr/bin/env Rscript
# ============================================================
# Stage 5 (on demand): explicit protein matrices after removing PPC1..k
# ============================================================
#
# Usage:
#   Rscript 05_export_ppc_residualized_proteome.R input_config.R 1 canonical
#   Rscript 05_export_ppc_residualized_proteome.R input_config.R 1 paper
#   Rscript 05_export_ppc_residualized_proteome.R input_config.R 1 paper_covariate_residualized
#
# These matrices are NOT required for the efficient REML fits: the analysis can
# work directly with the frozen natural-PPC feature columns.  This script exists
# so the exact protein-coordinate residualization is transparent and fully
# reproducible.

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=3L) stop("Usage: Rscript 05_export_ppc_residualized_proteome.R input_config.R k {canonical|paper|paper_covariate_residualized}")
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])))
source(file.path(here, "helpers.R"))
cfg <- read_input_config(args[1]); check_compute_node(cfg)
k <- as.integer(args[2]); scope <- args[3]
if (is.na(k) || k<0L || k>cfg$max_ppc) stopf("k must be between 0 and ", cfg$max_ppc)
if (!scope %in% c("canonical","paper","paper_covariate_residualized")) stopf("Unknown scope: ", scope)

s1 <- file.path(cfg$build_root, "01_canonical_proteome"); require_stage(s1)
s2 <- file.path(cfg$build_root, "02_natural_ppcs"); require_stage(s2)
s3 <- file.path(cfg$build_root, "03_paper_cohort"); require_stage(s3)
X <- readRDS(file.path(s1, "X_normalized_unresidualized.rds"))
pca <- readRDS(file.path(s2, "PCA_normalized_unresidualized.rds"))
paper <- readRDS(file.path(s3, "paper_cohort_fixed_effects.rds"))

Xr <- remove_leading_ppcs(X, pca, k)
if (scope != "canonical") Xr <- Xr[paper$row_index, , drop=FALSE]
if (scope == "paper_covariate_residualized") Xr <- qr.resid(paper$qrC, Xr)

outdir <- cfg$optional_large_export_root
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
out <- file.path(outdir, sprintf("X_%s_remove_PPC1_to_%02d.rds", scope, k))
saveRDS(Xr, out, compress=FALSE)

meta <- data.table(
  k=k, scope=scope, N=nrow(Xr), P=ncol(Xr), file=out,
  definition=if (k==0L) "No PPC removed" else paste0("Original protein coordinates after subtracting natural PPC1-PPC",k," reconstruction")
)
fwrite(meta, sub("\\.rds$", ".metadata.tsv", out), sep="\t")
message("Wrote: ", out)
