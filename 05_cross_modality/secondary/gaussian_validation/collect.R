#!/usr/bin/env Rscript
# Original Gaussian covariance-moment validation; seeds and simulation counts
# are unchanged. Geometry is a frozen licensed input, not fitted disease results.
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'shared/section_paths.R'))
pd_require_compute()
pd_work_directory('05_cross_modality/secondary/gaussian_validation')
source(pd_code_file('shared/legacy/workflow/cross_modality/fast_weighted_bivariate/common.R'))
ROOT <- getwd()
dir.create(file.path(ROOT,'simulations'),showWarnings=FALSE)
ff<-file.path(ROOT,'simulations',paste0('chunk_',1:7,'.tsv'));stopifnot(all(file.exists(ff)));u<-rbindlist(lapply(ff[1:4],fread));j<-rbindlist(lapply(ff[5:7],fread));stopifnot(nrow(u)==4000,nrow(j)==6000,all(is.finite(u$estimate)),all(is.finite(j$estimate)));fwrite(u,file.path(ROOT,'unimodal_gaussian_replicates.tsv'),sep='\t');fwrite(j,file.path(ROOT,'bimodal_gaussian_replicates.tsv'),sep='\t');fwrite(u[,.(estimate=mean(estimate),MCSE=sd(estimate)/sqrt(.N),n=.N),by=truth],file.path(ROOT,'unimodal_gaussian_summary.tsv'),sep='\t');fwrite(j[,.(estimate=mean(estimate),truth=unique(truth),MCSE=sd(estimate)/sqrt(.N),n=.N),by=.(setting,component)],file.path(ROOT,'bimodal_gaussian_summary.tsv'),sep='\t');writeLines('1000 Gaussian replicates per setting; all weights learned in the single-modality model and held fixed in joint estimation.',file.path(ROOT,'SIMULATIONS_COMPLETE'))
