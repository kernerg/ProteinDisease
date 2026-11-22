#!/usr/bin/env Rscript
# ============================================================
# Fit one INDIVIDUAL natural PPC vs the remainder (current data/model)
# ============================================================
#
# Model for PPC j:
#   Cov(Y) = K_j x Sigma_j + K_-j x Sigma_-j + I x Sigma_E
#   K_j + K_-j = K_full exactly.
#
# This is the current bivariate C0/C10 analogue of the validated
# PPC_basis_exact_v5 exact two-random partition.  It answers the Fig. 2c
# question: what fraction of the total protein-associated disease component is
# allocated to this PPC axis when that axis and the remainder are estimated
# jointly?

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 3L) {
  stop("Usage: Rscript ppc_axes/01_fit_individual_ppc_partition.R config.R ICD PPC_NUMBER")
}

config_file <- normalizePath(args[1])
code <- as.character(args[2])
j <- as.integer(args[3])

e <- new.env(parent=baseenv()); sys.source(config_file, envir=e); cfg <- as.list(e)
if (!is.finite(j) || j < 1L || j > cfg$MAX_PPC) stop("PPC_NUMBER outside 1:MAX_PPC")

this_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])
package_root <- dirname(dirname(dirname(normalizePath(this_file))))
source(file.path(package_root, "core", "model", "lowrank_multivariate_reml.R"))
source(file.path(package_root, "core", "model", "lowrank_multivariate_two_random_reml.R"))

need <- function(f) { if (!file.exists(f)) stop("Missing required file: ", f); f }

base_input_file <- need(file.path(
  cfg$PDV_PRIMARY_BIVARIATE_INPUT_ROOT, code, "bivariate_full_k00.rds"
))
full_fit_file <- need(file.path(
  cfg$PDV_PSD_CONSTRAINED_REFERENCE_ROOT, "model_fits", code, "bivariate_full_k00", "fit.rds"
))
geom_file <- need(file.path(
  cfg$INPUT_BUILD_ROOT, "04_analysis_geometry", "geometry.rds"
))

x <- readRDS(base_input_file)
full_fit <- readRDS(full_fit_file)
g <- readRDS(geom_file)

if (!identical(x$metadata$model_type, "bivariate") ||
    !identical(x$metadata$mode, "full") || as.integer(x$metadata$k) != 0L) {
  stop("Base model input is not the bivariate full k=0 reference")
}
if (!isTRUE(full_fit$fit_ok)) stop("Full bivariate reference is not a valid fit for ", code)
if (j > ncol(g$Aall)) stop("PPC index exceeds current geometry")

outdir <- file.path(cfg$PPC_AXES_OUTROOT, "individual", code, sprintf("PPC%02d_vs_rest", j))
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
complete_file <- file.path(outdir, "COMPLETE")
if (file.exists(complete_file) && file.exists(file.path(outdir, "summary.tsv"))) {
  message(code, " PPC", j, ": already complete")
  quit(save="no", status=0)
}

A_top <- g$Aall[,j,drop=FALSE]
n_eff <- as.numeric(x$metadata$n_eff)
trace_full <- sum(g$lambda)/n_eff
trace_top <- sum(A_top^2)/n_eff
trace_rem <- trace_full-trace_top
if (!is.finite(trace_rem) || trace_rem <= 0) stop("Invalid remainder trace")
if (abs(trace_full-1) > 1e-6) warning("Current full kernel trace is not exactly 1: ", trace_full)

fit_file <- file.path(outdir, "fit.rds")
if (file.exists(fit_file)) {
  fit <- readRDS(fit_file)
  message("Reusing checkpointed individual-PPC fit: ", fit_file)
} else {
  fit <- fit_multivariate_two_random_partition(
    input=x,
    A_top=A_top,
    full_reference=full_fit,
    maxit=cfg$PPC_AXES_TWO_RANDOM_MAXIT,
    nll_tolerance=cfg$PPC_AXES_NLL_TOLERANCE
  )
  saveRDS(fit, fit_file)
  fwrite(as.data.table(fit$optimizer_starts), file.path(outdir, "optimizer_starts.tsv"), sep="\t")
}

contrast <- as.numeric(x$metadata$contrasts$incident_0to10)
cc <- partition_contrast_components(fit, contrast, trace_top, trace_rem)

scales <- as.data.table(x$metadata$liability_scales)
z <- scales[
  as.character(interval)==as.character(cfg$PRIMARY_INTERVAL) &
  as.character(liability_model)==as.character(cfg$PRIMARY_LIABILITY_MODEL)
]
if (nrow(z) != 1L || !isTRUE(z$scale_valid[1]) || !is.finite(z$scale[1]) || z$scale[1] <= 0)
  stop("Cannot identify valid primary liability scale")
scale <- as.numeric(z$scale[1])

den <- cc$V_top_observed + cc$V_remainder_observed + cc$V_residual_observed
H_top <- scale * cc$V_top_observed/den
H_rem <- scale * cc$V_remainder_observed/den
H_total <- scale * (cc$V_top_observed+cc$V_remainder_observed)/den
share <- cc$top_share

pv <- as.numeric(g$variance$variance_fraction[j])
if (!is.finite(pv) || pv <= 0) stop("Invalid natural PPC variance fraction")

summary <- data.table(
  code=code,
  PPC_number=j,
  PPC=paste0("PPC",j),
  model="bivariate_exact_two_random_individual_PPC_vs_rest",
  interval=cfg$PRIMARY_INTERVAL,
  liability_model=cfg$PRIMARY_LIABILITY_MODEL,
  proteome_variance_fraction=pv,
  projected_trace_top_fraction=trace_top/trace_full,
  projected_trace_remainder_fraction=trace_rem/trace_full,
  H_PPC=H_top,
  H_remainder=H_rem,
  H_protein_total=H_total,
  disease_component_fraction=share,
  enrichment_vs_proteomic_variance=share/pv,
  V_PPC_observed=cc$V_top_observed,
  V_remainder_observed=cc$V_remainder_observed,
  V_residual_observed=cc$V_residual_observed,
  fit_ok=isTRUE(fit$fit_ok),
  convergence=as.integer(fit$convergence),
  nll=as.numeric(fit$nll),
  nested_null_nll=as.numeric(fit$nested_null_nll),
  nll_gain_vs_full_null=as.numeric(fit$nll_gain_vs_full_null),
  nested_null_ok=isTRUE(fit$nested_null_ok),
  full_null_matches_reference=isTRUE(fit$full_null_matches_reference),
  n_incident_0to10=as.integer(x$metadata$n_incident_0to10),
  scale=scale
)

fwrite(summary, file.path(outdir, "summary.tsv"), sep="\t")
writeLines(c(
  paste0("base_input=", normalizePath(base_input_file)),
  paste0("full_fit=", normalizePath(full_fit_file)),
  paste0("geometry=", normalizePath(geom_file)),
  paste0("PPC=", j),
  "kernel_identity=K_PPC + K_remainder = K_full (exact feature partition)",
  "model=two random components estimated jointly; no PPC fixed effects",
  paste0("completed=", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"))
), file.path(outdir, "provenance.txt"))
writeLines("complete", complete_file)

message(
  "Finished ", code, " PPC", j,
  ": disease fraction=", signif(share,5),
  "; enrichment=", signif(share/pv,5),
  "; nested-null match=", fit$full_null_matches_reference
)
