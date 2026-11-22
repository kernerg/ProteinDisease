#!/usr/bin/env Rscript
# ============================================================
# Cumulative PPC1:k removal + fixed add-back, k=0..10
# ============================================================
#
# For each k>0, fit the matched pair:
#
# REMOVAL ONLY
#   Cov(Y) = K_remainder(k) x Sigma_P + I x Sigma_E
#
# FIXED ADD-BACK
#   same K_remainder(k) random component
#   + k fixed directions spanning natural PPC1,...,PPCk.
#
# Thus the random kernel is IDENTICAL between the paired models.  The second
# fit asks how much disease variance is recovered when the removed PPC scores
# are explicitly returned as fixed effects.  This is a representation/
# reincorporation analysis and must not be interpreted as the random-component
# decomposition used by 01_fit_individual_ppc_partition.R.

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript ppc_axes/02_fit_cumulative_removal_addback.R config.R ICD")
}

config_file <- normalizePath(args[1])
code <- as.character(args[2])
e <- new.env(parent=baseenv()); sys.source(config_file, envir=e); cfg <- as.list(e)

this_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])
package_root <- dirname(dirname(dirname(normalizePath(this_file))))
source(file.path(package_root, "core", "model", "lowrank_multivariate_reml.R"))
source(file.path(package_root, "core", "model", "liability_scale.R"))
source(file.path(package_root, "core", "model", "kernel_trace.R"))

need <- function(f) { if (!file.exists(f)) stop("Missing required file: ", f); f }
base_input_file <- need(file.path(cfg$PDV_PRIMARY_BIVARIATE_INPUT_ROOT, code, "bivariate_full_k00.rds"))
full_fit_file <- need(file.path(cfg$PDV_PSD_CONSTRAINED_REFERENCE_ROOT, "model_fits", code, "bivariate_full_k00", "fit.rds"))
full_summary_file <- need(file.path(cfg$PDV_PSD_CONSTRAINED_REFERENCE_ROOT, "model_fits", code, "bivariate_full_k00", "summary.tsv"))
geom_file <- need(file.path(cfg$INPUT_BUILD_ROOT, "04_analysis_geometry", "geometry.rds"))

base <- readRDS(base_input_file)
full_fit <- readRDS(full_fit_file)
full_summary <- fread(full_summary_file)
g <- readRDS(geom_file)
if (!isTRUE(full_fit$fit_ok)) stop("Full bivariate reference is not valid for ", code)
if (nrow(full_summary)!=1L) stop("Expected one full-reference summary row")

root <- file.path(cfg$PPC_AXES_OUTROOT, "cumulative", code)
dir.create(root, recursive=TRUE, showWarnings=FALSE)
checkpoint <- file.path(root, "cumulative_removal_addback.tsv")

n_eff <- as.numeric(base$metadata$n_eff)
trace_full <- sum(g$lambda)/n_eff
if (!is.finite(trace_full) || trace_full <= 0) stop("Invalid full trace")

# Use the same primary liability-scale row for every matched model.
scales <- as.data.table(base$metadata$liability_scales)
zscale <- scales[
  as.character(interval)==as.character(cfg$PRIMARY_INTERVAL) &
  as.character(liability_model)==as.character(cfg$PRIMARY_LIABILITY_MODEL)
]
if (nrow(zscale)!=1L || !isTRUE(zscale$scale_valid[1])) stop("Invalid primary liability scale")
scale <- as.numeric(zscale$scale[1])
contrast <- as.numeric(base$metadata$contrasts$incident_0to10)

component_from_summary <- function(tab) {
  if (nrow(tab)!=1L) stop("Expected exactly one primary summary row")
  vr <- as.numeric(tab$V_random_observed)
  vf <- as.numeric(tab$V_fixed_bias_corrected_observed)
  ve <- as.numeric(tab$V_residual_observed)
  den <- vr+vf+ve
  if (!is.finite(den) || den<=0) return(c(random=NA_real_, fixed=NA_real_, total=NA_real_))
  c(
    random=scale*vr/den,
    fixed=scale*vf/den,
    total=scale*(vr+vf)/den
  )
}

rows <- list(data.table(
  code=code,
  k=0L,
  cumulative_natural_proteome_variance_fraction=0,
  projected_trace_removed_fraction=0,
  projected_trace_remainder_fraction=trace_full,
  pi2_full_reference=as.numeric(full_summary$PDV_liability),
  pi2_removed_only=as.numeric(full_summary$PDV_liability),
  pi2_remainder_with_fixed=as.numeric(full_summary$PDV_liability),
  pi2_fixed_PPC=0,
  pi2_reincorporated=as.numeric(full_summary$PDV_liability),
  fixed_rank=0L,
  removed_fit_ok=isTRUE(full_fit$fit_ok),
  fixed_fit_ok=isTRUE(full_fit$fit_ok),
  n_incident_0to10=as.integer(base$metadata$n_incident_0to10)
))

for (k in seq_len(cfg$MAX_PPC)) {
  message(code, ": cumulative PPC1:", k)
  A <- g$Aall[,seq_len(k),drop=FALSE]
  tr_removed <- sum(A^2)/n_eff
  tr_rem <- trace_full-tr_removed
  if (!is.finite(tr_rem) || tr_rem <= 0) stop("Invalid remainder trace at k=",k)

  qq <- qr(A, tol=max(cfg$EIGEN_TOLERANCE, sqrt(.Machine$double.eps)))
  if (qq$rank != k) stop("Removed PPC span is rank deficient at k=",k)
  Q <- qr.Q(qq, complete=FALSE)
  if (max(abs(crossprod(Q)-diag(k))) > 1e-7) stop("Fixed PPC span is not orthonormal")

  fit_one <- function(mode, Qfixed) {
    od <- file.path(root, sprintf("k%02d",k), mode)
    dir.create(od, recursive=TRUE, showWarnings=FALSE)
    fit_file <- file.path(od,"fit.rds")
    sum_file <- file.path(od,"summary.tsv")

    if (file.exists(fit_file) && file.exists(sum_file)) {
      return(list(fit=readRDS(fit_file), summary=fread(sum_file), source="ppc_axes_checkpoint"))
    }

    x <- base
    x$A_removed <- A
    x$Q_fixed <- Qfixed
    x$metadata$k <- k
    x$metadata$mode <- mode
    # IMPORTANT: the stochastic random component is the exact feature
    # remainder in BOTH paired fits.  The trace used for its reported variance
    # is therefore the same exact K_remainder trace in both models.
    # Keep the fitted stochastic kernel identical in the paired models, but
    # report its variance on the same fixed-effect-conditional scale as the
    # validated PPC_basis_exact_v5 implementation.  With no PPC fixed effects
    # (removed_only), this is the raw exact feature-remainder trace.  With the
    # PPC1:k span included as fixed effects, REML projects that span out, so
    # the effective remainder trace is tr[(I-QQ') K_full (I-QQ')] / n_eff.
    # Because K_top lies entirely inside span(Q), this is also
    # tr[(I-QQ') K_remainder (I-QQ')] / n_eff.
    trace_info <- kernel_trace_components(
      lambda=g$lambda,
      A_removed=A,
      Q_fixed=Qfixed,
      n_eff=n_eff,
      mode=mode
    )
    x$metadata$kernel_trace_full <- trace_info$full
    x$metadata$kernel_trace_removed_feature_exact <- trace_info$removed_feature_exact
    x$metadata$kernel_trace_removed_fixed_projection <- trace_info$removed_fixed_projection
    x$metadata$kernel_trace_remainder <- trace_info$remainder
    x$metadata$kernel_trace_definition <- trace_info$definition
    x$metadata$natural_proteome_variance_fraction_removed <-
      sum(g$variance$variance_fraction[seq_len(k)])

    # PPC architecture fits are owned by PPC/primary and are never borrowed
    # from PDV/primary.  Reuse occurs only through the PPC checkpoint above.
    fit <- fit_multivariate_lowrank_reml(x, maxit=cfg$PPC_AXES_ADDBACK_MAXIT)
    fit_source <- "ProteinDisease_Paper_PPC_primary"

    tab <- as.data.table(summarize_liability_scale(
      fit, x$metadata, x$metadata$liability_scales,
      contrast=contrast,
      interval=cfg$PRIMARY_INTERVAL,
      primary_liability_model=cfg$PRIMARY_LIABILITY_MODEL
    ))
    tab <- tab[is_primary==TRUE]
    if (nrow(tab)!=1L) stop("Expected one primary liability row")

    saveRDS(fit,fit_file)
    fwrite(tab,sum_file,sep="\t")
    fwrite(as.data.table(fit$optimizer_starts),file.path(od,"optimizer_starts.tsv"),sep="\t")
    writeLines(c(
      paste0("mode=",mode),
      paste0("k=",k),
      paste0("fit_source=",fit_source),
      paste0("random_kernel_trace_reported=",format(x$metadata$kernel_trace_remainder,digits=16)),
      paste0("raw_exact_remainder_trace=",format(tr_rem,digits=16)),
      paste0("fixed_rank=",ncol(Qfixed)),
      "random_kernel_before_fixed_projection=exact feature remainder after removing PPC1:k",
      "fixed_addback=orthonormal basis spanning the same k removed natural PPC scores",
      paste0("trace_definition=",x$metadata$kernel_trace_definition)
    ),file.path(od,"provenance.txt"))
    list(fit=fit,summary=tab,source=fit_source)
  }

  rem <- fit_one("removed_only", matrix(numeric(0),nrow=length(g$lambda),ncol=0L))
  add <- fit_one("fixed_addback", Q)

  if (rem$fit$removed_rank != k || add$fit$removed_rank != k || add$fit$fixed_rank != k)
    stop("Rank contract failed at k=",k)

  rem_comp <- component_from_summary(rem$summary)
  add_comp <- component_from_summary(add$summary)

  rows[[length(rows)+1L]] <- data.table(
    code=code,
    k=k,
    cumulative_natural_proteome_variance_fraction=
      sum(g$variance$variance_fraction[seq_len(k)]),
    projected_trace_removed_fraction=tr_removed,
    projected_trace_remainder_fraction=tr_rem,
    pi2_full_reference=as.numeric(full_summary$PDV_liability),
    pi2_removed_only=as.numeric(rem$summary$PDV_liability),
    pi2_remainder_with_fixed=unname(add_comp["random"]),
    pi2_fixed_PPC=unname(add_comp["fixed"]),
    pi2_reincorporated=unname(add_comp["total"]),
    V_remainder_removed_only=as.numeric(rem$summary$V_random_observed),
    V_residual_removed_only=as.numeric(rem$summary$V_residual_observed),
    V_remainder_with_fixed=as.numeric(add$summary$V_random_observed),
    V_fixed_PPC=as.numeric(add$summary$V_fixed_bias_corrected_observed),
    V_residual_with_fixed=as.numeric(add$summary$V_residual_observed),
    fixed_rank=as.integer(add$fit$fixed_rank),
    removed_fit_source=rem$source,
    fixed_fit_source=add$source,
    removed_fit_ok=isTRUE(rem$fit$fit_ok),
    fixed_fit_ok=isTRUE(add$fit$fit_ok),
    n_incident_0to10=as.integer(base$metadata$n_incident_0to10)
  )

  fwrite(rbindlist(rows,fill=TRUE),checkpoint,sep="\t")
}

final <- rbindlist(rows,fill=TRUE)
final[, removed_only_vs_full := pi2_removed_only/pi2_full_reference]
final[, reincorporated_vs_full := pi2_reincorporated/pi2_full_reference]
fwrite(final,checkpoint,sep="\t")
writeLines("complete",file.path(root,"COMPLETE"))
message("Finished cumulative PPC removal/add-back: ",code)
