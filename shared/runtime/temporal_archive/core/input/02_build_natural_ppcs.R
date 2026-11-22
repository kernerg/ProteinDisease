#!/usr/bin/env Rscript
# ============================================================
# Stage 2: natural protein PCs (PPCs)
# ============================================================
#
# PCA is computed on the COMPLETE canonical normalized protein matrix BEFORE
# any disease, covariate, or PPC1 residualization.  These loadings are frozen
# and define PPC1, PPC2, ... everywhere downstream.

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=1L) stop("Usage: Rscript 02_build_natural_ppcs.R input_config.R")
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])))
source(file.path(here, "helpers.R"))
cfg <- read_input_config(args[1]); check_compute_node(cfg)

prev <- file.path(cfg$build_root, "01_canonical_proteome"); require_stage(prev)
stage <- file.path(cfg$build_root, "02_natural_ppcs"); start_stage(stage)
X <- readRDS(file.path(prev, "X_normalized_unresidualized.rds"))

message("Computing full protein covariance eigendecomposition: N=", nrow(X), ", P=", ncol(X))
pca <- compute_natural_pca(X, cfg$basis_eigen_tolerance)
pca$definition <- "natural_protein_only_before_covariate_projection"

saveRDS(pca, file.path(stage, "PCA_normalized_unresidualized.rds"), compress=FALSE)
fwrite(pca$variance, file.path(stage, "PPC_variance_explained.tsv"), sep="\t")

n_export <- min(20L, ncol(pca$scores))
score_table <- data.table(IID=rownames(pca$scores))
for (j in seq_len(n_export)) score_table[[paste0("PPC",j)]] <- pca$scores[,j]
fwrite(score_table, file.path(stage, "PPC1_to_PPC20_scores.tsv.gz"), sep="\t")

saveRDS(list(
  definition=pca$definition,
  N=nrow(X), P=ncol(X), rank=pca$rank,
  pca=file.path(stage, "PCA_normalized_unresidualized.rds"),
  variance=file.path(stage, "PPC_variance_explained.tsv")
), file.path(stage, "manifest.rds"))

finish_stage(stage)
message("Stage 2 complete: PPC1 variance fraction = ", signif(pca$variance$variance_fraction[1],6))
