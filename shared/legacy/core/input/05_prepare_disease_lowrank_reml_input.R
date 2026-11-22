#!/usr/bin/env Rscript
# ============================================================
# CANONICAL INPUT BUILDER: disease traits + modality geometry -> low-rank REML input
# ============================================================
#
# This script is the bridge between DATA and MODEL.
# It does not fit REML.  Its only job is to construct the exact generic input
# expected by model/lowrank_multivariate_reml.R.
#
# Usage:
#   Rscript input_build/05_prepare_disease_lowrank_reml_input.R config.R E11 1 removed_only bivariate
#   Rscript input_build/05_prepare_disease_lowrank_reml_input.R config.R E11 1 fixed_addback trivariate
#
# mode:
#   full          : k must be 0; full protein kernel, no PPC fixed effects
#   removed_only  : remove natural PPC1:k from the random protein kernel
#   fixed_addback : same random remainder + PPC1:k as phenotype-specific fixed
#                   effects
#
# Disease phenotype source:
#   1. If DISEASE_TRAIT_ROOT/<CODE>.rds exists, build sufficient statistics
#      directly from C0/C10 or C0/C5/C10 participant-level traits and the package's rebuilt
#      spectral basis.
#   2. Otherwise reuse the verified v5 stats.rds, but still combine it with the
#      package's independently rebuilt protein/PPC geometry.

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 5L) {
  stop("Usage: Rscript input_build/05_prepare_disease_lowrank_reml_input.R config.R CODE k full|removed_only|fixed_addback bivariate|trivariate")
}

config_file <- normalizePath(args[1])
code <- args[2]
k <- as.integer(args[3])
mode <- args[4]
model_type <- args[5]
if (!mode %in% c("full","removed_only","fixed_addback")) stop("Unknown mode: ", mode)
if (!model_type %in% c("bivariate","trivariate")) stop("Unknown model_type: ", model_type)
if (!is.finite(k) || k < 0L) stop("k must be >=0")
if (mode == "full" && k != 0L) stop("full mode requires k=0")

e <- new.env(parent=baseenv()); sys.source(config_file, envir=e); cfg <- as.list(e)
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])
package_root <- dirname(dirname(dirname(normalizePath(this_file))))
source(file.path(package_root, "core", "model", "kernel_trace.R"))
source(file.path(package_root, "core", "model", "canonical_lowrank_input.R"))

input_root <- cfg$INPUT_BUILD_ROOT
geom_file <- if (!is.null(cfg$PDV_SHARED_FULL_PROTEOME_GEOMETRY_FILE))
  cfg$PDV_SHARED_FULL_PROTEOME_GEOMETRY_FILE else
  file.path(input_root, "04_analysis_geometry", "geometry.rds")
spec_file <- if (!is.null(cfg$PDV_SHARED_FULL_PROTEOME_SPECTRAL_BASIS_FILE))
  cfg$PDV_SHARED_FULL_PROTEOME_SPECTRAL_BASIS_FILE else
  file.path(input_root, "04_analysis_geometry", "spectral_basis.rds")
paper_file <- file.path(input_root, "03_paper_cohort", "paper_cohort_fixed_effects.rds")
for (f in c(geom_file,spec_file,paper_file)) if (!file.exists(f)) stop("Missing rebuilt input: ", f)

g <- readRDS(geom_file)
spectral <- readRDS(spec_file)
paper <- readRDS(paper_file)
if (!identical(as.character(spectral$eid), as.character(paper$eid)))
  stop("Spectral basis and paper cohort participant order differ")
if (k > min(cfg$MAX_PPC, g$P)) stop("k is outside configured PPC range")
if (length(g$lambda) != ncol(spectral$U)) stop("Geometry/spectral rank mismatch")
if (max(abs(as.numeric(g$lambda)-as.numeric(spectral$lambda))) > 1e-8*max(g$lambda))
  stop("Geometry and spectral basis use different eigenvalues")

# ---------- construct disease sufficient statistics ----------
trait_file <- if (!is.null(cfg$DISEASE_TRAIT_ROOT) && nzchar(cfg$DISEASE_TRAIT_ROOT)) {
  file.path(cfg$DISEASE_TRAIT_ROOT, paste0(code, ".rds"))
} else ""

if (isTRUE(cfg$FRESH_BUILD_REQUIRE_TRAITS) && (!nzchar(trait_file) || !file.exists(trait_file)))
  stop("Fresh build requires newly constructed participant traits: ", trait_file)

if (nzchar(trait_file) && file.exists(trait_file)) {
  d <- readRDS(trait_file)
  need <- if (model_type == "bivariate") c("eid","C0","C10") else c("eid","C0","C5","C10")
  miss <- setdiff(need, names(d))
  if (length(miss)) stop("Disease trait file missing: ", paste(miss, collapse=", "))
  idx <- match(as.character(paper$eid), as.character(d$eid))
  if (anyNA(idx)) stop("Disease trait file does not contain the complete paper cohort")
  Y <- if (model_type == "bivariate") {
    cbind(C0=as.numeric(d$C0[idx]), C10=as.numeric(d$C10[idx]))
  } else {
    cbind(C0=as.numeric(d$C0[idx]), C5=as.numeric(d$C5[idx]), C10=as.numeric(d$C10[idx]))
  }
  if (any(!is.finite(Y))) stop("Disease traits contain non-finite values")

  # Ordinary fixed effects are removed through the shared canonical input
  # builder before entering the spectral likelihood.
  ss <- canonical_build_multivariate_sufficient_statistics(Y,paper$qrC,spectral$U)
  Z <- ss$Z
  Yperp <- ss$Yperp
  n_perp <- spectral$n_perp
  disease_source <- normalizePath(trait_file)

  # Prefer a complete liability-scale table when the participant-level disease
  # object provides one.  A single legacy liability_scale value is accepted as
  # a fallback, but then only the configured primary transformation is available.
  if (!is.null(d$liability_scales)) {
    liability_scales <- if (is.data.frame(d$liability_scales)) {
      as.data.table(d$liability_scales)
    } else if (is.list(d$liability_scales) && !is.null(d$liability_scales$table)) {
      as.data.table(d$liability_scales$table)
    } else stop("d$liability_scales must be a table or list containing $table")
  } else if (!is.null(d$scales) && is.list(d$scales) && !is.null(d$scales$table)) {
    liability_scales <- as.data.table(d$scales$table)
  } else if (!is.null(d$liability_scale)) {
    liability_scales <- data.table(
      interval=cfg$PRIMARY_INTERVAL,
      liability_model=cfg$PRIMARY_LIABILITY_MODEL,
      scale=as.numeric(d$liability_scale),
      scale_valid=is.finite(as.numeric(d$liability_scale)) && as.numeric(d$liability_scale)>0
    )
  } else {
    stop("Participant-level disease object must provide liability_scales/scales$table or liability_scale")
  }
  n_incident <- if (model_type == "bivariate") sum(Y[,2]-Y[,1]) else sum(Y[,3]-Y[,1])
  n_incident_early <- if (model_type == "trivariate") sum(Y[,2]-Y[,1]) else NA_integer_
  n_incident_late  <- if (model_type == "trivariate") sum(Y[,3]-Y[,2]) else NA_integer_
} else {
  # Reuse phenotype sufficient statistics only.  Protein/PPC geometry still
  # comes from this package's independent input-build stages.
  stats_file <- file.path(cfg$V5_ROOT, "phenotypes", code, "stats.rds")
  if (!file.exists(stats_file)) stop("No participant-level trait file and no saved stats: ", stats_file)
  s <- readRDS(stats_file)
  Zall <- as.matrix(s$stats$Z)
  Yperp_all <- as.matrix(s$stats$Yperp)

  trait_names <- colnames(Zall)
  if (is.null(trait_names) && ncol(Zall)==3L) trait_names <- c("C0","C5","C10")
  wanted_traits <- if (model_type == "bivariate") c("C0","C10") else c("C0","C5","C10")
  if (is.null(trait_names) || !all(wanted_traits %in% trait_names))
    stop("Cannot identify required traits in saved stats: ", paste(wanted_traits, collapse=", "))
  jj <- match(wanted_traits, trait_names)
  Z <- Zall[,jj,drop=FALSE]
  Yperp <- Yperp_all[jj,jj,drop=FALSE]
  n_perp <- as.integer(s$stats$n_perp)
  if (length(s$stats$lambda)!=length(g$lambda) ||
      max(abs(as.numeric(s$stats$lambda)-as.numeric(g$lambda))) > 1e-8*max(g$lambda))
    stop("Disease statistics use a different protein spectral geometry")

  # Eigenvalues alone do not identify spectral coordinates: eigenvectors can
  # change sign or rotate in repeated eigenspaces. Saved Z is coordinate-bound.
  source_geometry <- file.path(cfg$V5_ROOT, "common", "geometry.rds")
  if (!file.exists(source_geometry)) stop("Missing geometry for saved disease statistics")
  source_g <- readRDS(source_geometry)
  if (!identical(dim(source_g$Aall), dim(g$Aall)) ||
      max(abs(source_g$Aall-g$Aall)) > 1e-8*max(1,abs(source_g$Aall)))
    stop("Saved disease statistics use different spectral coordinates. Reuse their exact geometry or provide participant-level traits via DISEASE_TRAIT_ROOT.")
  if (n_perp != g$n_perp || n_perp != spectral$n_perp)
    stop("Disease statistics and geometry have different residual dimensions")

  liability_scales <- as.data.table(s$scales$table)
  zscale <- liability_scales[
    as.character(interval)==as.character(cfg$PRIMARY_INTERVAL) &
    as.character(liability_model)==as.character(cfg$PRIMARY_LIABILITY_MODEL)
  ]
  if (nrow(zscale)!=1L || !isTRUE(zscale$scale_valid[1]))
    stop("Cannot identify valid primary liability scale")

  prov <- file.path(cfg$V5_ROOT, "phenotypes", code, "reuse_provenance.tsv")
  n_incident <- if (file.exists(prov)) {
    pp <- fread(prov)
    if ("n_incident_0to10" %in% names(pp)) as.integer(pp$n_incident_0to10[1]) else NA_integer_
  } else NA_integer_
  disease_source <- normalizePath(stats_file)
  # Exact interval-specific counts are optional metadata when reusing saved
  # sufficient statistics; they do not enter the likelihood.
  n_incident_early <- NA_integer_
  n_incident_late <- NA_integer_
}

# ---------- translate PPC choice into generic kernel/fixed-effect matrices ----------
A_removed <- if (k==0L) matrix(numeric(0), nrow=length(g$lambda), ncol=0L) else g$Aall[,seq_len(k),drop=FALSE]

Q_fixed <- matrix(numeric(0), nrow=length(g$lambda), ncol=0L)
if (mode == "fixed_addback" && k > 0L) {
  qq <- qr(A_removed, tol=max(cfg$EIGEN_TOLERANCE, sqrt(.Machine$double.eps)))
  if (qq$rank != k) stop("Removed PPC span is rank deficient")
  Q_fixed <- qr.Q(qq, complete=FALSE)
  if (max(abs(crossprod(Q_fixed)-diag(k))) > 1e-7)
    stop("Fixed PPC basis is not orthonormal")
}

n_eff <- length(g$lambda) + n_perp
trace_info <- kernel_trace_components(
  lambda=g$lambda,
  A_removed=A_removed,
  Q_fixed=Q_fixed,
  n_eff=n_eff,
  mode=mode
)
full_trace <- trace_info$full
trace_removed_feature <- trace_info$removed_feature_exact
trace_removed_fixed_projection <- trace_info$removed_fixed_projection
trace_remainder <- trace_info$remainder

model_input <- list(
  Z=Z,
  Yperp=Yperp,
  lambda=as.numeric(g$lambda),
  n_perp=as.integer(n_perp),
  # The specified random component excludes PPC1:k. Use that covariance
  # for GLS coefficient uncertainty as well as the restricted likelihood.
  # A full-kernel GLS covariance would add the removed random PPC variance
  # to the fixed-effect noise correction despite the same restricted fit.
  A_removed=A_removed,
  Q_fixed=Q_fixed,
  metadata=list(
    code=code,
    model_type=model_type,
    traits=if (model_type == "bivariate") c("C0","C10") else c("C0","C5","C10"),
    contrasts=if (model_type == "bivariate") {
      list(incident_0to10=c(-1,1))
    } else {
      list(early_0to5=c(-1,1,0), late_5to10=c(0,-1,1), incident_0to10=c(-1,0,1))
    },
    k=k,
    mode=mode,
    protein_count=g$P,
    spectral_rank=length(g$lambda),
    n_eff=n_eff,
    kernel_trace_full=full_trace,
    kernel_trace_removed_feature_exact=trace_removed_feature,
    kernel_trace_removed_fixed_projection=trace_removed_fixed_projection,
    kernel_trace_remainder=trace_remainder,
    kernel_trace_definition=trace_info$definition,
    fixed_effect_covariance_convention=if (mode == "fixed_addback") "remainder_kernel_GLS" else NA_character_,
    natural_proteome_variance_fraction_removed=if (k==0L) 0 else sum(g$variance$variance_fraction[seq_len(k)]),
    primary_interval=cfg$PRIMARY_INTERVAL,
    primary_liability_model=cfg$PRIMARY_LIABILITY_MODEL,
    liability_scales=liability_scales,
    n_incident_0to10=n_incident,
    n_incident_0to5=n_incident_early,
    n_incident_5to10=n_incident_late,
    disease_source=disease_source,
    geometry_source=normalizePath(geom_file)
  )
)

# Route each model to its scientific analysis directory.
#   bivariate full-K k=0  -> PDV/primary
#   trivariate full-K k=0 -> Temporal/primary/broad_window
#   PPC removal/add-back  -> PPC/primary
analysis_root <- if (k == 0L && mode == "full") {
  if (model_type == "bivariate") {
    cfg$PDV_PRIMARY_ROOT
  } else {
    cfg$TEMPORAL_SECONDARY_PSD_TRIVARIATE_PROTEIN_ROOT
  }
} else {
  cfg$PPC_PRIMARY_ROOT
}
model_input$metadata$analysis_root <- analysis_root

model_input_root <- if (k == 0L && mode == "full" && model_type == "bivariate" &&
                        !is.null(cfg$PDV_PRIMARY_BIVARIATE_INPUT_ROOT)) {
  cfg$PDV_PRIMARY_BIVARIATE_INPUT_ROOT
} else if (k == 0L && mode == "full" && model_type == "trivariate" &&
           !is.null(cfg$TEMPORAL_PRIMARY_PROTEIN_MODEL_INPUT_ROOT)) {
  cfg$TEMPORAL_PRIMARY_PROTEIN_MODEL_INPUT_ROOT
} else {
  file.path(analysis_root, "model_inputs")
}
model_input$metadata$model_input_root <- model_input_root
outdir <- file.path(model_input_root, code)
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
outfile <- file.path(outdir, sprintf("%s_%s_k%02d.rds", model_type, mode, k))
saveRDS(model_input, outfile, compress=FALSE)
message("Wrote model-ready input: ", outfile)
