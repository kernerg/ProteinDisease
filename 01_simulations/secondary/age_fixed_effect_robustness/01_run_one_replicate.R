#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=3L)
  stop("Usage: Rscript 01_run_one_replicate.R config.R DESIGN TASK_ID")

config_file <- normalizePath(args[1])
design <- tolower(args[2])
task_id <- as.integer(args[3])

this_file <- sub(
  "^--file=",
  "",
  grep("^--file=",commandArgs(),value=TRUE)[1]
)

here <- dirname(normalizePath(this_file))

# Reuse the shared simulation helpers and the manuscript model routines.
package_root <- normalizePath(file.path(here, "..", "..", "..", "shared", "legacy"))
source(file.path(here, "..", "..", "shared", "simulation_helpers.R"))

cfg <- sim_read_config(config_file)

root <- file.path(
  cfg$SIMULATION_PDV_AGE_R2_ROOT,
  design
)

mdir <- file.path(root,"manifests")

manifest_file <- file.path(
  mdir,
  "replicate_manifest.tsv"
)

scenario_file <- file.path(
  mdir,
  "scenario_manifest.tsv"
)

if (!file.exists(manifest_file) ||
    !file.exists(scenario_file))
  stop("Missing age-R2 simulation manifests")

rm <- fread(manifest_file)
sc <- fread(scenario_file)

if (!is.finite(task_id) ||
    task_id<1L ||
    task_id>nrow(rm))
  stop("Invalid task_id")

r <- rm[task_id]

s <- sc[
  scenario_id==r$scenario_id
]

if (nrow(s)!=1L)
  stop("Could not resolve scenario ",r$scenario_id)

geom_file <- sim_geometry_file(
  cfg,
  r$geometry_id
)

if (!file.exists(geom_file))
  stop("Missing shared geometry: ",geom_file)

geom <- readRDS(geom_file)

# ------------------------------------------------------------
# Same package machinery as the current primary simulations
# and empirical primary PDV estimator.
# ------------------------------------------------------------

source(
  file.path(
    package_root,
    "core",
    "model",
    "lowrank_multivariate_reml.R"
  )
)

source(
  file.path(
    package_root,
    "core",
    "model",
    "liability_scale.R"
  )
)

source(
  file.path(
    package_root,
    "core",
    "model",
    "unbounded_lowrank_reml.R"
  )
)

source(
  file.path(
    package_root,
    "workflow",
    "legacy",
    "fresh_build",
    "01_simulation_functions.R"
  )
)

source(
  file.path(
    package_root,
    "workflow",
    "legacy",
    "fresh_build",
    "liability_scales.R"
  )
)

maxit <- as.integer(
  cfg$SIMULATION_PDV_RP_MAXIT %||% 1800L
)

seed <- as.integer(r$seed)
set.seed(seed)

outdir <- file.path(
  root,
  "results",
  s$scenario_id
)

dir.create(
  outdir,
  recursive=TRUE,
  showWarnings=FALSE
)

outfile <- file.path(
  outdir,
  sprintf(
    "rep_%05d.tsv",
    as.integer(r$replicate_id)
  )
)

if (file.exists(outfile)) {
  message("Result exists; reusing: ",outfile)
  quit(save="no",status=0L)
}

thetaP <- as.numeric(s$pdv_true)
thetaE <- 1-thetaP

gamma <- as.numeric(s$gamma)
K0 <- as.numeric(s$K0)
age_r2_true <- as.numeric(s$age_r2_true)

# ------------------------------------------------------------
# Generate protein-associated and residual liability.
#
# Identical dense-kernel generating architecture to the primary
# PDV simulations.
# ------------------------------------------------------------

G <- sim_kernel_random_effect(
  geom,
  thetaP,
  seed+101L
)

E <- as.numeric(
  sim_residual_random_effect(
    geom,
    matrix(thetaE,1,1),
    seed+211L
  )
)

Rlatent <- G+E

# ------------------------------------------------------------
# Generate nested cumulative disease outcomes from the same
# age-linear threshold model.
# ------------------------------------------------------------

tr <- sim_age_linear_traits(
  Rlatent,
  geom$age,
  gamma,
  K0
)

dt <- data.table(
  C0=tr$C0,
  C5=tr$C5,
  C10=tr$C10,
  AGE=geom$age
)

# ------------------------------------------------------------
# Re-estimate gamma and threshold.
#
# Generating values are NOT supplied to the estimator.
# This is the same calibration used in the main simulations and
# empirical analysis.
# ------------------------------------------------------------

age_fit <- fit_age_linear_temporal_model(
  dt$C0,
  dt$C5,
  dt$C10,
  dt$AGE
)

scales <- make_scales_v5(
  dt,
  age_fit
)$table

sc10 <- sim_scale_row(
  scales,
  "0-10 years",
  "age_linear"
)

scale10 <- as.numeric(sc10$scale)

# ------------------------------------------------------------
# EXACT PRIMARY PDV MODEL
#
# cumulative (C0,C10)
#      ->
# interval basis (C10-C0,C0)
#      ->
# bivariate unbounded low-rank REML
#
# Age is already included in geom$C and projected out.
# ------------------------------------------------------------

inp <- sim_make_model_input(
  geom,
  cbind(
    C0=tr$C0,
    C10=tr$C10
  ),
  c(
    "C0",
    "C10"
  ),
  scales,
  paste0(
    s$scenario_id,
    "_B"
  )
)

fit <- tryCatch(
  fit_bivariate_unbounded_lowrank_reml(
    inp,
    reference_fit=NULL,
    maxit=maxit
  ),
  error=function(e)e
)

# ------------------------------------------------------------
# Diagnostics
# ------------------------------------------------------------

age_component <-
  gamma *
  (
    geom$age -
    mean(geom$age)
  )

realized_age_r2_additive <-
  var(age_component) /
  (
    var(Rlatent) +
    var(age_component)
  )

realized_age_r2_total <-
  var(age_component) /
  var(
    Rlatent +
    age_component
  )

base <- data.table(
  design=design,
  scenario_id=s$scenario_id,
  replicate_id=as.integer(r$replicate_id),
  seed=seed,

  family="pdv_age_fixed_effect_r2",

  estimator=
    "bivariate_unbounded_lowrank_REML_C0_C10minusC0",

  estimand=
    "PDV_0to10",

  pdv_true=thetaP,

  age_r2_true=
    age_r2_true,

  gamma_true=
    gamma,

  K0_target=
    K0,

  realized_age_r2_additive=
    realized_age_r2_additive,

  realized_age_r2_total=
    realized_age_r2_total,

  realized_pdv_full=
    var(G)/var(Rlatent),

  realized_var_G=
    var(G),

  realized_var_E=
    var(E),

  cov_Rlatent_age=
    cov(Rlatent,geom$age),

  gamma_hat=
    age_fit$gamma,

  threshold_true=
    tr$T,

  threshold_hat=
    age_fit$T,

  age_fit_convergence=
    age_fit$convergence,

  liability_scale_0to10=
    scale10,

  prevalence_C0=
    mean(tr$C0),

  prevalence_C10=
    mean(tr$C10),

  incident_risk_0to10=
    sum(tr$C10-tr$C0) /
    sum(tr$C0==0L),

  n_prevalent=
    sum(tr$C0),

  n_incident_0to5=
    sum(tr$C5-tr$C0),

  n_incident_5to10=
    sum(tr$C10-tr$C5),

  n_incident_0to10=
    sum(tr$C10-tr$C0),

  N=geom$N,
  P=geom$P,
  kernel_rank=geom$rank
)

if (inherits(fit,"error")) {

  out <- copy(base)

  out[, `:=`(
    estimate=NA_real_,
    bias=NA_real_,
    squared_error=NA_real_,
    fit_ok=FALSE,
    status=conditionMessage(fit)
  )]

} else {

  pdv <- sim_component_pdv(
    fit$fit,
    fit$input_interval,
    c(1,0),
    scale10
  )$pdv_liability

  out <- copy(base)

  out[, `:=`(
    estimate=pdv,
    bias=pdv-thetaP,
    squared_error=(pdv-thetaP)^2,
    fit_ok=isTRUE(fit$fit$fit_ok),
    status="ok"
  )]
}

fwrite(
  out,
  outfile,
  sep="\t"
)

saveRDS(
  list(
    task=r,
    scenario=s,
    results=out
  ),
  sub(
    "\\.tsv$",
    ".rds",
    outfile
  ),
  compress=FALSE
)

message(
  "Age-R2 simulation complete: ",
  s$scenario_id,
  " replicate ",
  r$replicate_id,
  " -> ",
  outfile
)
