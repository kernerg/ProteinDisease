#!/usr/bin/env Rscript
# Assemble the four retained-design computational controls for SF13.
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'shared/section_paths.R'))
pd_work_directory('05_cross_modality/secondary/prior_design_controls')
suppressPackageStartupMessages(library(data.table))
codes <- readLines(pd_result_file('fold_jobs/codes.txt'))
points <- rbindlist(lapply(file.path('results',paste0(codes,'.tsv')),fread))
reference <- rbindlist(lapply(file.path('reml_reference',paste0(codes,'.tsv')),fread))
model <- c(protein='protein',snp='snp',history='icd',metabolomics='metabolomics')
summaries <- list()
for (component_name in names(model)) {
  model_name <- model[[component_name]]
  x <- points[model==model_name & component==model_name,.(code,fast=H,n_incident)]
  y <- reference[component==component_name,.(code,REML)]
  z <- merge(x,y,by='code')
  stopifnot(nrow(z)==125L,!anyDuplicated(z$code))
  fwrite(z,paste0(component_name,'_real_125.tsv'),sep='\t')
  summaries[[component_name]] <- data.table(modality=component_name,n=nrow(z),
    Pearson=cor(z$fast,z$REML),mean_fast=weighted.mean(z$fast,z$n_incident),
    mean_REML=weighted.mean(z$REML,z$n_incident))
}
fwrite(rbindlist(summaries),'real_agreement_summary.tsv',sep='\t')
