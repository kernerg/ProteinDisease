#!/usr/bin/env Rscript
# Recreate all SF1 inputs from saved simulation fits, without fitting models.
suppressPackageStartupMessages(library(data.table))
root<-Sys.getenv('PD_RUN_ROOT');code<-Sys.getenv('PD_EXPANDED_CODE_ROOT')
stopifnot(nzchar(root),nzchar(code))
out<-file.path(root,'figures/supplementary/figure_data/s01');dir.create(out,recursive=TRUE,showWarnings=FALSE)
x<-fread(file.path(root,'01_simulations/primary/pdv_rp_validation/full/summary/pdv_estimator_validation_results.tsv'))
x[estimator=='bivariate_unbounded_lowrank_REML_C0_C10minusC0',estimator:='modelD_bivariate']
x[estimator=='trivariate_unbounded_lowrank_REML_C0_C5minusC0_C10minusC5',estimator:='modelD_trivariate']
y<-x[family=='pdv_age_linear' & architecture=='kernel_dense' & fit_ok & is.finite(estimate)]
a<-y[estimator%in%c('univariate_prevalent_excluded','univariate_prevalent_excluded_latent') & is.finite(cor_GE_selected)]
a[,analysis:=ifelse(estimator=='univariate_prevalent_excluded','Binary disease + liability transformation','Continuous latent liability')]
fwrite(a,file.path(out,'ED1a_selection_induced_dependence.tsv'),sep='\t')
b<-dcast(y[estimand=='PDV_0to10' & estimator%in%c('modelD_bivariate','modelD_trivariate')],scenario_id+replicate_id+true_value~estimator,value.var='estimate')
setnames(b,c('modelD_bivariate','modelD_trivariate'),c('biv','tri'))
stopifnot(all(is.finite(b$biv)),all(is.finite(b$tri)))
b[,difference_bivariate_minus_trivariate:=biv-tri]
fwrite(b,file.path(out,'ED1b_bivariate_vs_trivariate_PDV.tsv'),sep='\t')
# Stratify the Monte Carlo bootstrap by original simulation setting.
v<-x[family=='pdv_age_linear' & estimand=='PDV_0to10' & estimator%in%c('modelD_bivariate','modelD_trivariate','univariate_prevalent_excluded')]
file<-file.path(out,'PDV_uncertainty_replicates.tsv');fwrite(v,file,sep='\t')
expected<-v[fit_ok & is.finite(estimate) & is.finite(se) & se>0,.(n_valid=.N,empirical_sd=sd(estimate),rms_reported_se=sqrt(mean(se^2))),by=.(estimator,scenario_id)]
fwrite(expected,file.path(out,'PDV_uncertainty_by_setting.tsv'),sep='\t')
bootstrap<-file.path(code,'01_simulations/secondary/diagnostics/bootstrap_reproducible.R')
status<-system2(file.path(R.home('bin'),'Rscript'),shQuote(c(bootstrap,file,file.path(out,'PDV_uncertainty_by_setting.tsv'),file.path(out,'SuppFig1c_analytical_SE_bar_summary.tsv'))))
if(status!=0L)stop('PDV uncertainty bootstrap failed.')
c<-fread(file.path(out,'SuppFig1c_analytical_SE_bar_summary.tsv'))
c[,method:=c(univariate_prevalent_excluded='Univariate',modelD_bivariate='Bivariate',modelD_trivariate='Trivariate')[estimator]]
fwrite(c,file.path(out,'SuppFig1c_analytical_SE_bar_summary.tsv'),sep='\t')
# The same complete-functional SE calculation and fixed bootstrap seed as the
# final manuscript. Probability and liability calibration are held conditional.
sim<-file.path(root,'01_simulations/primary/rp_selection_validation/full/summary')
bootstrap<-file.path(code,'01_simulations/secondary/diagnostics/bootstrap_corrected_correlation.R')
status<-system2(file.path(R.home('bin'),'Rscript'),shQuote(c(bootstrap,file.path(sim,'analytical_results.tsv'),file.path(sim,'original_normalized_corrected_points.tsv'),out)))
if(status!=0L)stop('Corrected correlation uncertainty bootstrap failed.')
