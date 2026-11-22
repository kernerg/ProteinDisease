#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if(length(args)<1L || length(args)>2L) stop('Usage: Rscript 00_design_manifest.R config.R [smoke|pilot|full]')
config_file <- normalizePath(args[1]); design <- if(length(args)==2L)tolower(args[2]) else 'pilot'
if(!design%in%c('smoke','pilot','full')) stop('design must be smoke, pilot, or full')
this_file <- sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1]); here <- dirname(normalizePath(this_file))
package_root <- normalizePath(file.path(here, "..", "..", "..", "shared", "legacy"))
source(file.path(here, "..", "..", "shared", "simulation_helpers.R"))
cfg <- sim_read_config(config_file)
root <- file.path(cfg$SIMULATION_RP_ONESTEP_ROOT,design)
mdir <- file.path(root,'manifests'); dir.create(mdir,recursive=TRUE,showWarnings=FALSE)
ival <- function(name,default) as.integer(cfg[[name]] %||% default)
dval <- function(name,default) as.numeric(cfg[[name]] %||% default)
seed0 <- ival('SIMULATION_PDV_RP_BASE_SEED',20260929L)+900000L

if(design=='smoke') {
  geom <- data.table(geometry_id='G_RP_ONESTEP_SMOKE',N=1200L,P=60L,module_count=6L,module_rho=.30,seed=seed0+1L)
  rp <- c(.8,1); reps <- 2L
} else if(design=='pilot') {
  geom <- data.table(geometry_id='G_RP_ONESTEP_PILOT',N=ival('SIMULATION_PDV_RP_PILOT_N',8000L),
                     P=ival('SIMULATION_PDV_RP_PILOT_P',300L),module_count=ival('SIMULATION_PDV_RP_PILOT_MODULES',15L),
                     module_rho=dval('SIMULATION_PDV_RP_MODULE_RHO',.30),seed=seed0+11L)
  rp <- c(0,.5,.8,.95,.99,1); reps <- max(50L,ival('SIMULATION_PDV_RP_INITIAL_REPS',50L))
} else {
  geom <- data.table(geometry_id='G_RP_ONESTEP_FULL',N=ival('SIMULATION_PDV_RP_FULL_N',30000L),
                     P=ival('SIMULATION_PDV_RP_FULL_P',1000L),module_count=ival('SIMULATION_PDV_RP_FULL_MODULES',25L),
                     module_rho=dval('SIMULATION_PDV_RP_MODULE_RHO',.30),seed=seed0+21L)
  rp <- c(0,.5,.8,.95,.99,1); reps <- max(100L,ival('SIMULATION_PDV_RP_FULL_INITIAL_REPS',100L))
}

# Exact Gaussian scenarios are the primary unbiasedness test.  Equal marginal
# variances are used across the full r grid; at/near r=1 we additionally test
# asymmetric marginal magnitudes to ensure the result is not a symmetry artifact.
sc <- data.table(family='rp_gaussian_exact',rp_true=rp,pdv_early=.20,pdv_late=.20,residual_r=.25,primary_validation=TRUE)
if(design!='smoke') {
  extra <- rbindlist(lapply(c(.95,.99,1),function(r) data.table(
    family='rp_gaussian_exact',rp_true=r,
    pdv_early=c(.05,.40),pdv_late=c(.40,.05),residual_r=.25,primary_validation=TRUE
  )))
  sc <- rbindlist(list(sc,extra),fill=TRUE)
  # Nested binary scenarios are robustness only, not the proof of unbiasedness.
  stress <- data.table(family='rp_nested_binary_stress',rp_true=c(.8,1),pdv_early=.20,pdv_late=.20,
                       residual_r=.25,primary_validation=FALSE)
  sc <- rbindlist(list(sc,stress),fill=TRUE)
}
sc[,`:=`(geometry_id=geom$geometry_id[1],design=design,scenario_index=.I)]
sc[,scenario_id:=sprintf('RP1_%03d',scenario_index)]
sc[,n_reps_initial:=reps]
if(design!='smoke') {
  rp1_reps <- if(identical(design,'full')) 500L else 200L
  sc[family=='rp_gaussian_exact' & abs(rp_true-1)<1e-12,
     n_reps_initial:=pmax(n_reps_initial,rp1_reps)]
}
sc[,interpretation:=ifelse(primary_validation,
  'Exact Gaussian validation of bounded versus one-step unbounded rP',
  'Nested binary threshold/event-selection robustness stress test')]

repman <- sc[,{
  rr <- seq_len(n_reps_initial[1]);
  .(replicate_id=rr,seed=seed0+scenario_index[1]*100000L+rr*1009L)
},by=.(scenario_id,scenario_index,design,family,geometry_id)]
repman[,task_id:=seq_len(.N)]

fwrite(geom,file.path(mdir,'geometry_manifest.tsv'),sep='\t')
fwrite(sc,file.path(mdir,'scenario_manifest.tsv'),sep='\t')
fwrite(repman,file.path(mdir,'replicate_manifest.tsv'),sep='\t')
fwrite(data.table(design=design,n_scenarios=nrow(sc),n_tasks=nrow(repman),created=as.character(Sys.time())),
       file.path(mdir,'STATUS.tsv'),sep='\t')
cat('Wrote ',design,' one-step rP design: ',nrow(sc),' scenarios; ',nrow(repman),' tasks\n',sep='')
cat('Root: ',root,'\n',sep='')
