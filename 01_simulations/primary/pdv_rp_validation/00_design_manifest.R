#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)<1L || length(args)>2L) stop("Usage: Rscript 00_design_manifest.R config.R [smoke|pilot|full]")
config_file <- normalizePath(args[1]); design <- if(length(args)==2L)tolower(args[2]) else "pilot"
if (!design %in% c("smoke","pilot","full")) stop("design must be smoke, pilot, or full")
this_file <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1]); here <- dirname(normalizePath(this_file))
source(file.path(here, "..", "..", "shared", "simulation_helpers.R"))
cfg <- sim_read_config(config_file)
root <- sim_design_root(cfg,design); mdir <- sim_manifest_dir(cfg,design)
dir.create(mdir,recursive=TRUE,showWarnings=FALSE)

ival <- function(name,default) as.integer(cfg[[name]] %||% default)
dval <- function(name,default) as.numeric(cfg[[name]] %||% default)
base_seed <- ival("SIMULATION_PDV_RP_BASE_SEED",20260929L)
initial <- if(design=="smoke") 1L else if(design=="pilot") ival("SIMULATION_PDV_RP_INITIAL_REPS",50L) else ival("SIMULATION_PDV_RP_FULL_INITIAL_REPS",100L)

if (design=="smoke") {
  geom <- data.table(geometry_id="G_SMOKE",N=1200L,P=60L,module_count=6L,module_rho=.30,seed=base_seed+1L)
} else if (design=="pilot") {
  geom <- data.table(
    geometry_id="G_PILOT",
    N=ival("SIMULATION_PDV_RP_PILOT_N",8000L),
    P=ival("SIMULATION_PDV_RP_PILOT_P",300L),
    module_count=ival("SIMULATION_PDV_RP_PILOT_MODULES",15L),
    module_rho=dval("SIMULATION_PDV_RP_MODULE_RHO",.30),
    seed=base_seed+11L
  )
} else {
  geom <- data.table(
    geometry_id="G_FULL",
    N=ival("SIMULATION_PDV_RP_FULL_N",30000L),
    P=ival("SIMULATION_PDV_RP_FULL_P",1000L),
    module_count=ival("SIMULATION_PDV_RP_FULL_MODULES",25L),
    module_rho=dval("SIMULATION_PDV_RP_MODULE_RHO",.30),
    seed=base_seed+21L
  )
}

pdv_base <- if(design=="smoke") {
  data.table(pdv_true=.20,K0=.05,gamma=.04,architecture="kernel_dense",n_causal=NA_integer_)
} else if(design=="pilot") {
  unique(rbindlist(list(
    data.table(pdv_true=c(.05,.20,.50),K0=.05,gamma=.04,architecture="kernel_dense",n_causal=NA_integer_),
    data.table(pdv_true=.20,K0=c(.02,.10),gamma=.04,architecture="kernel_dense",n_causal=NA_integer_),
    data.table(pdv_true=.20,K0=.05,gamma=c(.02,.06),architecture="kernel_dense",n_causal=NA_integer_)
  ),fill=TRUE))
} else {
  dense <- CJ(pdv_true=c(.05,.20,.50),K0=c(.02,.05,.10),gamma=c(.03,.05),unique=TRUE)
  dense[,`:=`(architecture="kernel_dense",n_causal=NA_integer_)]
  sparse <- data.table(pdv_true=.20,K0=.05,gamma=.04,architecture="sparse_beta",n_causal=c(50L,200L))
  rbindlist(list(dense,sparse),fill=TRUE)
}
pdv_base[,`:=`(family="pdv_age_linear",pdv_early=NA_real_,pdv_late=NA_real_,rp_true=1,
               residual_r=NA_real_,p_early_cond=NA_real_,p_late_cond=NA_real_)]

rp_values <- if(design=="smoke") c(.8,1) else c(0,.5,.8,.95,1)
rpg <- data.table(rp_true=rp_values)
rpg[,`:=`(family="rp_gaussian_exact",pdv_true=NA_real_,pdv_early=.20,pdv_late=.20,
          K0=NA_real_,gamma=NA_real_,architecture="kernel_dense",n_causal=NA_integer_,
          residual_r=.25,p_early_cond=NA_real_,p_late_cond=NA_real_)]
if (design=="full") {
  extra <- CJ(rp_true=c(.5,.8,.95),pair=c("low_high","high_low"),unique=TRUE)
  extra[,`:=`(family="rp_gaussian_exact",pdv_true=NA_real_,
              pdv_early=ifelse(pair=="low_high",.05,.40),
              pdv_late=ifelse(pair=="low_high",.40,.05),
              K0=NA_real_,gamma=NA_real_,architecture="kernel_dense",n_causal=NA_integer_,
              residual_r=.25,p_early_cond=NA_real_,p_late_cond=NA_real_)]
  extra[,pair:=NULL]
  rpg <- rbindlist(list(rpg,extra),fill=TRUE)
}

rps <- if(design=="smoke") data.table(rp_true=.8) else data.table(rp_true=c(.5,.8,1))
rps[,`:=`(family="rp_nested_binary_stress",pdv_true=NA_real_,pdv_early=.20,pdv_late=.20,
          K0=.05,gamma=.04,architecture="kernel_dense",n_causal=NA_integer_,
          residual_r=.25,p_early_cond=.05,p_late_cond=.05)]

sc <- rbindlist(list(pdv_base,rpg,rps),fill=TRUE)

# PDV0_NULL_CALIBRATION_V1
# Append null-PDV scenarios after all pre-existing scenarios so that
# existing scenario_index/scenario_id values and seeds remain unchanged.
if (design=="full") {
  pdv0 <- CJ(
    K0=c(.02,.05,.10),
    gamma=c(.03,.05),
    unique=TRUE
  )
  pdv0[,`:=`(
    family="pdv_age_linear",
    pdv_true=0,
    pdv_early=NA_real_,
    pdv_late=NA_real_,
    rp_true=NA_real_,
    architecture="kernel_dense",
    n_causal=NA_integer_,
    residual_r=NA_real_,
    p_early_cond=NA_real_,
    p_late_cond=NA_real_
  )]
  sc <- rbindlist(list(sc,pdv0),fill=TRUE)
}
sc[,geometry_id:=geom$geometry_id[1]]
sc[,design:=design]
sc[,primary_validation:=family %in% c("pdv_age_linear","rp_gaussian_exact") & architecture=="kernel_dense"]
sc[,rp_null_calibration_primary :=
     (family=="rp_gaussian_exact" & is.finite(rp_true) & abs(rp_true-1)<1e-12) |
     (family=="pdv_age_linear" & architecture=="kernel_dense" & abs(pdv_true-.20)<1e-12 & abs(K0-.05)<1e-12 & abs(gamma-.04)<1e-12)]
sc[,interpretation:=fifelse(family=="pdv_age_linear","PDV estimator validation; rP=1 nested-threshold calibration",
                     fifelse(family=="rp_gaussian_exact","Exact Gaussian likelihood validation of arbitrary rP",
                             "Nested binary event-selection stress test"))]
sc[,scenario_index:=seq_len(.N)]
sc[,scenario_id:=sprintf("%s_%03d",toupper(substr(family,1,3)),scenario_index)]
sc[,n_reps_initial:=initial]
# Give the rP=1 exact Gaussian null a somewhat larger first pass outside smoke mode.
if (design!="smoke") sc[family=="rp_gaussian_exact" & abs(rp_true-1)<1e-12,n_reps_initial:=max(initial,100L)]
setcolorder(sc,c("scenario_id","scenario_index","design","family","geometry_id","primary_validation","rp_null_calibration_primary","interpretation",
                 "pdv_true","pdv_early","pdv_late","rp_true","K0","gamma","architecture","n_causal","residual_r",
                 "p_early_cond","p_late_cond","n_reps_initial"))

repman <- sc[,{
  rr <- seq_len(n_reps_initial[1])
  .(replicate_id=rr,seed=base_seed+scenario_index[1]*100000L+rr*1009L)
},by=.(scenario_id,scenario_index,design,family,geometry_id)]
repman[,task_id:=seq_len(.N)]
setcolorder(repman,c("task_id","scenario_id","scenario_index","design","family","geometry_id","replicate_id","seed"))

fwrite(geom,file.path(mdir,"geometry_manifest.tsv"),sep="\t")
fwrite(sc,file.path(mdir,"scenario_manifest.tsv"),sep="\t")
fwrite(repman,file.path(mdir,"replicate_manifest.tsv"),sep="\t")
fwrite(data.table(design=design,n_geometries=nrow(geom),n_scenarios=nrow(sc),n_tasks=nrow(repman),created=as.character(Sys.time())),
       file.path(mdir,"STATUS.tsv"),sep="\t")
cat("Wrote ",design," simulation design: ",nrow(sc)," scenarios; ",nrow(repman)," replicate tasks\n",sep="")
cat("Manifest directory: ",mdir,"\n",sep="")
