#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly=TRUE)
if (length(args)<1L || length(args)>2L)
  stop("Usage: Rscript 00_design_manifest.R config.R [pilot|full]")

config_file <- normalizePath(args[1])
design <- if (length(args)==2L) tolower(args[2]) else "full"
if (!design %in% c("pilot","full")) stop("design must be pilot or full")

this_file <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])
here <- dirname(normalizePath(this_file))
source(file.path(here, "..", "..", "shared", "simulation_helpers.R"))

cfg <- sim_read_config(config_file)

root <- file.path(cfg$SIMULATION_PDV_AGE_R2_ROOT,design)
mdir <- file.path(root,"manifests")
dir.create(mdir,recursive=TRUE,showWarnings=FALSE)

# Reuse the exact synthetic-proteome geometry from the existing simulations.
geom_id <- if (design=="pilot") "G_PILOT" else "G_FULL"
geom_file <- sim_geometry_file(cfg,geom_id)

if (!file.exists(geom_file))
  stop(
    "Required shared simulation geometry is missing: ",
    geom_file,
    "\nDo NOT rebuild unless the canonical simulation geometry is genuinely absent."
  )

geom <- readRDS(geom_file)

pdv_true <- as.numeric(cfg$SIMULATION_PDV_AGE_R2_TRUE %||% .20)
K0 <- as.numeric(cfg$SIMULATION_PDV_AGE_R2_K0 %||% .05)
base_seed <- as.integer(cfg$SIMULATION_PDV_AGE_R2_BASE_SEED %||% 20261008L)

age_r2 <- if (design=="pilot") {
  c(.05,.20)
} else {
  as.numeric(
    cfg$SIMULATION_PDV_AGE_R2_VALUES %||%
      c(.01,.05,.10,.20,.40,.60)
  )
}

n_reps <- if (design=="pilot") {
  5L
} else {
  as.integer(cfg$SIMULATION_PDV_AGE_R2_REPS %||% 100L)
}

if (any(!is.finite(age_r2) | age_r2<=0 | age_r2>=1))
  stop(
    "All age R2 values must be strictly between 0 and 1. ",
    "Exact R2=0 is incompatible with the incident age-linear generator."
  )

if (!is.finite(pdv_true) || pdv_true<=0 || pdv_true>=1)
  stop("Invalid PDV truth")

if (!is.finite(K0) || K0<=0 || K0>=1)
  stop("Invalid baseline prevalence K0")

# Age-independent liability has generating variance:
#   Var(G)+Var(E) = PDV + (1-PDV) = 1.
#
# Choose gamma so that:
#
#   R2_age =
#     Var(gamma * AGE) /
#     [1 + Var(gamma * AGE)].
#
age_var <- var(geom$age)

sc <- data.table(age_r2_true=age_r2)

sc[, gamma :=
     sqrt(
       (age_r2_true/(1-age_r2_true)) /
       age_var
     )
]

sc[, `:=`(
  scenario_index=seq_len(.N),
  family="pdv_age_fixed_effect_r2",
  geometry_id=geom_id,
  pdv_true=pdv_true,
  K0=K0,
  age_variance=age_var,
  n_reps=n_reps
)]

sc[, scenario_id :=
     sprintf(
       "AGE_R2_%03d",
       round(1000*age_r2_true)
     )
]

setcolorder(
  sc,
  c(
    "scenario_id",
    "scenario_index",
    "family",
    "geometry_id",
    "pdv_true",
    "age_r2_true",
    "gamma",
    "K0",
    "age_variance",
    "n_reps"
  )
)

repman <- sc[,{
  rr <- seq_len(n_reps[1])

  .(
    replicate_id=rr,
    seed=
      base_seed +
      scenario_index[1]*100000L +
      rr*1009L
  )
},by=.(
  scenario_id,
  scenario_index,
  geometry_id
)]

repman[,task_id:=seq_len(.N)]

setcolorder(
  repman,
  c(
    "task_id",
    "scenario_id",
    "scenario_index",
    "geometry_id",
    "replicate_id",
    "seed"
  )
)

fwrite(
  sc,
  file.path(mdir,"scenario_manifest.tsv"),
  sep="\t"
)

fwrite(
  repman,
  file.path(mdir,"replicate_manifest.tsv"),
  sep="\t"
)

fwrite(
  data.table(
    design=design,
    geometry_id=geom_id,
    geometry_file=geom_file,
    n_scenarios=nrow(sc),
    n_tasks=nrow(repman),
    created=as.character(Sys.time())
  ),
  file.path(mdir,"STATUS.tsv"),
  sep="\t"
)

cat("Age-fixed-effect PDV robustness design: ",design,"\n",sep="")
cat("Geometry: ",geom_id," (REUSED; not rebuilt)\n",sep="")
cat("PDV truth: ",pdv_true,"\n",sep="")
cat("Age R2 values: ",paste(age_r2,collapse=", "),"\n",sep="")
cat("Replicates per setting: ",n_reps,"\n",sep="")
cat("Tasks: ",nrow(repman),"\n",sep="")
cat("Manifest directory: ",mdir,"\n",sep="")
