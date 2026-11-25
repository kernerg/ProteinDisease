#!/usr/bin/env Rscript
# Assemble SF7–14 from their scientific collectors. No models are fitted here.
# All names below refer to generated results, not an older figure bundle.
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'shared/section_paths.R'))
suppressPackageStartupMessages(library(data.table))
root <- Sys.getenv('PD_RUN_ROOT')
output <- pd_result_file('figures/supplementary/figure_data')
put <- function(source, section, name=basename(source)) {
  stopifnot(file.exists(source))
  destination <- file.path(output,section,name)
  dir.create(dirname(destination),recursive=TRUE,showWarnings=FALSE)
  if(normalizePath(source,mustWork=FALSE)!=normalizePath(destination,mustWork=FALSE))
    stopifnot(file.copy(source,destination,overwrite=TRUE))
}
write <- function(table,section,name) {
  path <- file.path(output,section,name)
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  fwrite(table,path,sep='\t')
}

# Localization: disease estimates, simulation calibration and medication contrasts.
put(pd_result_file('03_localization/primary/summary/disease_summary.tsv'),'s07')
for(name in c('SuppFig5_simulation_validation.tsv','SuppFig5c_simulated_architecture.tsv'))
  put(pd_result_file('01_simulations/secondary/localization_validation',name),'s07')
for(name in c('earlier.csv','medication_adjusted.csv','ranking_transitions.tsv'))
  put(pd_result_file('03_localization/secondary/medication_sensitivity',name),'s08')
put(pd_result_file('03_localization/secondary/medication_effects/individual_drug_sensitivity.tsv'),'s08')
for(name in c('disease_summary.tsv','weighted_comparisons.tsv','completion.tsv'))
  put(pd_result_file('03_localization/secondary/alternative_ranking',name),'s09')

# Protein-only prediction remains on residual liability. Its paired differences
# come from the shared resampling collector, not independent standard errors.
prediction <- pd_result_file('04_prediction/primary/uncertainty')
x <- dcast(fread(file.path(prediction,'disease_summary.tsv')),code~method,value.var='estimate')
x <- merge(x,fread(file.path(prediction,'paired_BLUP_tests.tsv')),by='code')
stopifnot(nrow(x)==125L,max(abs(x$HYBRID-x$BLUP-x$difference))<1e-10)
x[,rank:=frank(difference,ties.method='first')]
x[,FDR_group:=ifelse(FDR<.05,'FDR < 5%','FDR >= 5%')]
write(x,'s10','protein_only_comparison.tsv')
put(pd_result_file('04_prediction/secondary/leading_FE_vs_remaining_proteome/weighted_summary.tsv'),
    's10','refitted_weighted_summary.tsv')
labels <- c(baseline='Clinical',baseline_HYBRID='Clinical + BLUP+FE',baseline_sparse='Clinical + CZ')
med <- fread(pd_result_file('04_prediction/secondary/no_targeted_medication/weighted_summary.tsv'))
med[,predictor:=unname(labels[method])]
write(med,'s10','medication_free.tsv')
size <- fread(pd_result_file('04_prediction/secondary/training_size/weighted_summary.tsv'))
stopifnot(setequal(size$fraction,c(.5,.75,1)))
size[,predictor:=unname(labels[method])]
write(size,'s10','training_size.tsv')

# Clinical-inclusive PRS predictions use total liability; protein/PRS-only
# predictions use residual liability. Keep their separate source tables intact.
prs <- pd_result_file('04_prediction/secondary/external_scores')
put(file.path(prs,'marginal_clinical_disease.tsv'),'s11','disease_results.tsv')
put(file.path(prs,'marginal_clinical_weighted.tsv'),'s11','weighted_summary.tsv')
put(file.path(prs,'residual_disease_results.tsv'),'s11')
put(pd_result_file('04_prediction/secondary/cross_ancestry/tables/SuppTable_cross_ancestry_aggregate_results.tsv'),
    's12','aggregate_results.tsv')

# The retained Gaussian and earlier-design real-data controls are distinct
# from the current joint-modality fits. Do not substitute Fig5b estimates.
for(name in c('unimodal_gaussian_summary.tsv','bimodal_gaussian_summary.tsv'))
  put(pd_result_file('05_cross_modality/secondary/gaussian_validation',name),'s13')
for(name in c('protein_real_125.tsv','snp_real_125.tsv','history_real_125.tsv',
             'metabolomics_real_125.tsv','real_agreement_summary.tsv'))
  put(pd_result_file('05_cross_modality/secondary/prior_design_controls',name),'s13')

# Shared-deletion temporal diagnostics preserve covariance and common weights.
for(name in c('cross_interval_summary.tsv','paired_transfer_comparisons.tsv',
 'weighted_deletions.tsv','disease_gap_diagnostics.tsv','fixed_predictor_interval_contrasts.tsv',
 'aggregate_PDVs_vs_recovery_decomposition.tsv','diagonal_replay_validation.tsv'))
  put(pd_result_file('06_temporal/secondary/interval_prediction/diagnostics',name),'s14')
cat('Collected SF7–14 inputs from the canonical numerical results.\n')
