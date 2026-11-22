#!/usr/bin/env Rscript
# ============================================================
# Stage 1: build the canonical normalized proteome from RAW Olink
# ============================================================
#
# Canonical population (audited against the historical analysis):
#   Olink participant
#     ∩ White British
#     ∩ imputed-genotype availability
#   = 43,738 participants, in genotype-sample order.
#
# Per-protein transformation (audited to numerical precision):
#   raw NPX -> rank inverse-normalization of observed values
#           -> mean imputation after INT
#           -> centering / unit sample SD
#
# No covariate residualization, disease filtering, relatedness filtering, or
# paper-cohort restriction is applied here.

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=1L) stop("Usage: Rscript 01_prepare_canonical_proteome.R input_config.R")
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])))
source(file.path(here, "helpers.R"))
cfg <- read_input_config(args[1]); check_compute_node(cfg)

stage <- file.path(cfg$build_root, "01_canonical_proteome")
start_stage(stage)

message("Reading raw Olink source data...")
D <- fread(need_file(cfg$raw_olink), colClasses=list(character="eid"))
if (!"eid" %in% names(D)) stopf("Raw Olink file has no eid column")
if (anyNA(D$eid) || anyDuplicated(D$eid)) stopf("Raw Olink eids must be unique/non-missing")
if (nrow(D) != cfg$expected_raw_olink_n) stopf("Raw Olink N mismatch: ", nrow(D))

proteins <- setdiff(names(D), "eid")
unique_nonmissing(proteins, "Raw protein names")
if (length(proteins) != cfg$expected_canonical_p)
  stopf("Raw protein count mismatch: ", length(proteins))

# Raw individual-level protein missingness is saved for Stage 3.  It must be
# evaluated before the canonical genotype-availability restriction because the
# historical paper cohort applied relatedness first in the broader Olink+WB+
# covariate-complete population.
message("Calculating raw individual protein missingness...")
Xraw_all <- as.matrix(D[, ..proteins])
storage.mode(Xraw_all) <- "double"
raw_missingness <- rowMeans(!is.finite(Xraw_all))

wb <- read_one_column_ids(cfg$white_british_ids, "White-British IDs")
geno_ids <- read_genotype_sample_ids(cfg$genotype_sample)

eligible_set <- intersect(as.character(D$eid), wb)
canonical_ids <- geno_ids[geno_ids %in% eligible_set]
if (length(canonical_ids) != cfg$expected_canonical_n)
  stopf("Canonical N mismatch: ", length(canonical_ids), " vs ", cfg$expected_canonical_n)

j <- match_all(canonical_ids, D$eid, "Raw Olink participants")

message("Transforming ", length(proteins), " proteins in N=", length(canonical_ids), " canonical participants...")
X <- matrix(
  NA_real_,
  nrow=length(canonical_ids),
  ncol=length(proteins),
  dimnames=list(canonical_ids, proteins)
)

for (pp in seq_along(proteins)) {
  if (pp==1L || pp %% 100L == 0L || pp==length(proteins))
    message("  ", pp, "/", length(proteins), "  ", proteins[pp])
  X[,pp] <- rank_int_mean_impute_standardize(Xraw_all[j,pp])
}

rm(Xraw_all); gc()

if (any(!is.finite(X))) stopf("Canonical protein matrix contains non-finite values")
mu <- colMeans(X)
v <- apply(X, 2L, var)
if (max(abs(mu)) > cfg$numeric_tolerance || max(abs(v-1)) > cfg$numeric_tolerance)
  stopf("Rebuilt proteins are not centered/unit-SD as expected")

samples <- data.table(
  FID=canonical_ids,
  IID=canonical_ids,
  canonical_row=seq_along(canonical_ids)
)

fwrite(
  data.table(
    raw_row=seq_len(nrow(D)),
    eid=as.character(D$eid),
    protein_missing_rate=raw_missingness
  ),
  file.path(stage, "raw_olink_participant_qc.tsv.gz"),
  sep="\t"
)

fwrite(samples, file.path(stage, "samples.tsv"), sep="\t")
fwrite(data.table(protein=proteins, column_index=seq_along(proteins)),
       file.path(stage, "proteins.tsv"), sep="\t")

attrition <- data.table(
  stage=c(
    "raw_olink",
    "olink_and_white_british",
    "olink_white_british_genotype_available"
  ),
  N=c(
    nrow(D),
    length(intersect(as.character(D$eid), wb)),
    length(canonical_ids)
  )
)
fwrite(attrition, file.path(stage, "canonical_sample_attrition.tsv"), sep="\t")

saveRDS(X, file.path(stage, "X_normalized_unresidualized.rds"), compress=FALSE)

fwrite(
  hash_table(c(cfg$raw_olink, cfg$white_british_ids, cfg$genotype_sample)),
  file.path(stage, "input_hashes.tsv"),
  sep="\t"
)

saveRDS(list(
  definition="canonical_normalized_unresidualized_proteome_rebuilt_from_source",
  N=nrow(X),
  P=ncol(X),
  sample_definition="Olink + White British + imputed-genotype availability; genotype-sample order",
  preprocessing=paste(
    "Per protein: rank inverse-normalization of finite raw NPX values;",
    "post-INT mean imputation; centering and unit sample SD;",
    "no covariate residualization."
  ),
  x=file.path(stage, "X_normalized_unresidualized.rds"),
  participant_qc=file.path(stage, "raw_olink_participant_qc.tsv.gz"),
  source_files=c(cfg$raw_olink, cfg$white_british_ids, cfg$genotype_sample)
), file.path(stage, "manifest.rds"))

finish_stage(stage)
message("Stage 1 complete: N=", nrow(X), "; P=", ncol(X), "; ", stage)
