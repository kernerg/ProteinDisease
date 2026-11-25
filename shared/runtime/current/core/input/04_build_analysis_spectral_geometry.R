#!/usr/bin/env Rscript
# ============================================================
# Stage 4: common covariate-projected proteomic spectral geometry
# ============================================================
#
# This is the audited full-proteome construction used by the current package:
#   1. subset frozen natural PPC scores to the common paper cohort;
#   2. project every natural PPC score off the paper fixed effects;
#   3. divide by sqrt(P);
#   4. rescale ONCE so the full protein kernel has unit mean REML-space trace;
#   5. eigendecompose F'F and store the compact map Aall.
#
# Natural PPC directions are NOT re-estimated after projection.

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=1L) stop("Usage: Rscript 04_build_analysis_spectral_geometry.R input_config.R")
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])))
source(file.path(here, "helpers.R"))
cfg <- read_input_config(args[1]); check_compute_node(cfg)
package_root <- dirname(dirname(here))
source(file.path(package_root, "core", "model", "canonical_lowrank_input.R"))

s2 <- file.path(cfg$build_root, "02_natural_ppcs"); require_stage(s2)
s3 <- file.path(cfg$build_root, "03_paper_cohort"); require_stage(s3)
stage <- file.path(cfg$build_root, "04_analysis_geometry"); start_stage(stage)

pca <- readRDS(file.path(s2, "PCA_normalized_unresidualized.rds"))
paper <- readRDS(file.path(s3, "paper_cohort_fixed_effects.rds"))
P <- ncol(pca$scores); n_eff <- paper$N - paper$rankC

if (!identical(as.character(rownames(pca$scores)[paper$row_index]), as.character(paper$eid)))
  stopf("Paper/canonical participant alignment failed")

# Canonical modality-agnostic geometry builder.  For the protein analysis the
# feature coordinates are the frozen natural PPC scores, which is algebraically
# identical to the historical construction below but now shared with future
# metabolomic/genetic/modality inputs.
message("Computing canonical spectral decomposition of common projected proteomic kernel...")
cgeom <- canonical_build_lowrank_geometry(
  X=pca$scores[paper$row_index, , drop=FALSE],
  qrC=paper$qrC,
  eigen_tolerance=cfg$geometry_eigen_tolerance,
  normalize_feature_count=TRUE,
  unit_mean_reml_trace=TRUE
)
F <- cgeom$projected_feature_matrix
raw_trace_mean <- cgeom$raw_trace_mean
discarded_fraction <- cgeom$discarded_spectrum_fraction
lambda <- cgeom$lambda
U <- cgeom$U

# Aall is the map from frozen natural feature coordinates to retained spectral
# directions. Recover it from U'F; this is exactly diag(sqrt(lambda)) V'.
Aall <- crossprod(U,F)
if (max(abs(tcrossprod(Aall)-diag(lambda))) > 1e-6*max(lambda)) stopf("Aall spectral map failed validation")

geometry <- list(
  Aall=Aall,
  lambda=lambda,
  n_eff=n_eff,
  n_perp=n_eff-length(lambda),
  P=P,
  weights=colSums(Aall^2)/n_eff,
  variance=pca$variance,
  raw_trace_mean=raw_trace_mean,
  definition=paste(
    "Source-rebuilt common paper-covariate-projected natural-PPC feature geometry;",
    "natural PPCs frozen before projection; full kernel unit mean trace."
  )
)
saveRDS(geometry, file.path(stage, "geometry.rds"), compress=FALSE)

# Save the spectral participant basis explicitly.  Disease adapters can then
# construct Z = U'Y and Yperp directly from disease traits without repeating
# the expensive eigendecomposition.
saveRDS(
  list(
    U=U,
    lambda=lambda,
    eid=paper$eid,
    n_eff=n_eff,
    n_perp=n_eff-length(lambda),
    definition="Participant spectral basis of the common projected protein kernel"
  ),
  file.path(stage, "spectral_basis.rds"),
  compress=FALSE
)

saveRDS(list(F=F, eid=paper$eid, P=P, N=paper$N, n_eff=n_eff,
             definition="Unit-trace common natural-PPC feature matrix"),
        file.path(stage, "natural_feature_matrix.rds"), compress=FALSE)

# Compatibility/common cache for primary temporal continuous-time modeling.
# This object is rebuilt entirely from current source-derived intermediates; it
# replaces the historical temporal_cumulative_lowrank_common cache.
common_cache <- list(
  eid=as.character(paper$eid),
  N=paper$N,
  P=P,
  age=as.numeric(paper$age),
  qrC=paper$qrC,
  n_eff=n_eff,
  U=U,
  lambda=lambda,
  rankX=length(lambda),
  n_perp=n_eff-length(lambda),
  definition=paste(
    "Source-rebuilt common full-proteome spectral cache;",
    "43,738-person frozen natural basis -> 31,082-person paper cohort ->",
    "fixed-effect projection -> unit-trace full protein kernel."
  )
)
saveRDS(
  common_cache,
  file.path(stage, "common_protein_spectral_cache.rds"),
  compress=FALSE
)

# Explicit k=0..10 partition table.  K_top + K_remainder = K_full because this
# is a FEATURE partition, not a participant-space projector split.
rows <- rbindlist(lapply(0:cfg$max_ppc, function(k) {
  top <- if (k==0L) integer() else seq_len(k)
  rem <- if (k==P) integer() else seq.int(k+1L, P)
  tr_top <- if (length(top)) sum(Aall[,top,drop=FALSE]^2)/n_eff else 0
  tr_rem <- if (length(rem)) sum(Aall[,rem,drop=FALSE]^2)/n_eff else 0
  data.table(
    k=k,
    natural_variance_fraction=if (k) sum(pca$variance$variance_fraction[seq_len(k)]) else 0,
    projected_trace_top_fraction=tr_top,
    projected_trace_remainder_fraction=tr_rem,
    trace_sum=tr_top+tr_rem
  )
}))
if (max(abs(rows$trace_sum-1)) > 1e-7) stopf("Feature partitions do not reconstruct full trace")
fwrite(rows, file.path(stage, "PPC1_to_k_partition_geometry.tsv"), sep="\t")
fwrite(pca$variance, file.path(stage, "variance_spectrum.tsv"), sep="\t")

fwrite(
  data.table(
    input_stage_2=normalizePath(s2),
    input_stage_3=normalizePath(s3),
    N=paper$N,
    fixed_effect_rank=paper$rankC,
    n_eff=n_eff,
    P=P,
    retained_rank=length(lambda),
    raw_trace_mean=raw_trace_mean,
    discarded_spectrum_fraction=discarded_fraction
  ),
  file.path(stage, "geometry_manifest.tsv"),
  sep="\t"
)

finish_stage(stage)
message("Stage 4 complete: rank=", length(lambda), "; n_eff=", n_eff)
