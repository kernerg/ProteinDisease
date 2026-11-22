source('snp/check_projection.R')
# The zero-extra-covariate branch is precisely the saved production likelihood.
ref <- file.path(Sys.getenv('PD_EXPANDED_REFERENCE_ROOT', unset=file.path(Sys.getenv("PD_SOURCE_ROOT"), "intermediate/expanded_release/reference_inputs")), 'snp_reference')
rows <- lapply(c('E03','E11','I10','N18'),function(cd){
  input <- readRDS(file.path(ref,cd,'model_input_interval_basis.rds'))
  fit <- readRDS(file.path(ref,cd,'fit.rds'))
  value <- snp_engine$unbounded_reml_fullK_nll_from_covariances(input,fit$Sigma_P,fit$Sigma_E)
  delta <- value-fit$nll
  stopifnot(abs(delta)<1e-6+1e-10*abs(fit$nll))
  data.table(code=cd,likelihood_difference=delta)
})
fwrite(rbindlist(rows),'05_cross_modality/primary/protein_snp_comparison/original_likelihood_controls.tsv',sep='\t')
fwrite(data.table(test='fixed-effect spectral versus explicit kernel projection',max_error=max(abs(errors))),
       '05_cross_modality/primary/protein_snp_comparison/projection_equivalence.tsv',sep='\t')
writeLines('Canonical likelihood reproduction and explicit-projection equivalence passed',
           '05_cross_modality/primary/protein_snp_comparison/ENGINE_VALIDATED')
