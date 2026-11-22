#!/usr/bin/env Rscript
# Writes the planned simulation design only. It does NOT generate simulated
# outcomes and does NOT make claims about estimator bias.
suppressPackageStartupMessages(library(data.table))
args<-commandArgs(trailingOnly=TRUE)
if(length(args)!=1L)stop('Usage: Rscript simulation/model_comparison/00_design_manifest.R config.R')
e<-new.env(parent=baseenv());sys.source(normalizePath(args[1]),envir=e);cfg<-as.list(e)
out<-cfg$SIMULATION_METHOD_COMPARISON_ROOT;dir.create(out,recursive=TRUE,showWarnings=FALSE)

estimators<-data.table(
 estimator_id=c('univariate_psd_spectral','univariate_unconstrained_spectral','gcta_psd','gcta_unconstrained','multivariate_psd_cumulative','multivariate_unconstrained_cumulative_legacy','modelD_interval_basis'),
 estimator=c('Univariate spectral PSD','Univariate spectral unconstrained','GCTA PSD','GCTA unconstrained','Cumulative multivariate PSD','Legacy cumulative multivariate unconstrained','Model D interval-basis unconstrained'),
 phenotype_basis=c('interval','interval','interval','interval','cumulative','cumulative','interval'),
 component_constraint=c('PSD','unconstrained','PSD','unconstrained','PSD','symmetric unconstrained','symmetric unconstrained'),
 implementation=c('spectral','spectral','GCTA','GCTA','spectral','spectral','spectral')
)

scenarios<-CJ(
 simulation_stage=c('gaussian_spectral','binary_age_liability'),
 temporal_model=c('univariate_0to10','bivariate_0to10','trivariate_0to5_5to10'),
 true_component=c(0,0.0025,0.005,0.01,0.02,0.05),
 true_cross_window_r=c(0,0.5,0.9,1),
 kernel_geometry=c('protein_low_rank','snp_full_rank'),
 component_model=c('single_component','two_component_correlated'),
 phenotype_sampling=c('full_cumulative_cohort','baseline_disease_free_riskset')
)
scenarios[temporal_model!='trivariate_0to5_5to10',true_cross_window_r:=NA_real_]
scenarios<-unique(scenarios)
scenarios[,scenario_id:=sprintf('S%05d',seq_len(.N))]
setcolorder(scenarios,c('scenario_id',setdiff(names(scenarios),'scenario_id')))

fwrite(estimators,file.path(out,'estimator_manifest.tsv'),sep='\t')
fwrite(scenarios,file.path(out,'scenario_manifest.tsv'),sep='\t')
fwrite(data.table(status='DESIGN_ONLY',note='No simulation results have been generated; this manifest is a future-analysis scaffold.'),file.path(out,'STATUS.tsv'),sep='\t')
message('Simulation design manifest written to ',out,' (no simulations run).')
