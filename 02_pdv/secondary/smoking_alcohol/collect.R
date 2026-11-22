#!/usr/bin/env Rscript
# Collect exposure-specific liability shares and paired covariate-omission PDVs.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=1L)stop('Usage: collect.R settings.R')
script <- sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
source(file.path(dirname(normalizePath(script)),'helpers.R'))
settings <- read_settings(args[1])
root <- settings$output_directory
covariates <- fread(file.path(root,'covariate_contributions.tsv'))
codes <- sort(unique(covariates$code))
groups <- c('smoking','alcohol','smoking_and_alcohol')
stopifnot(length(codes)==125L,nrow(covariates)==125L*3L*3L,
          !anyDuplicated(covariates[,.(code,group,year)]),
          all(is.finite(covariates$unique_CPDV)),
          all(covariates$unique_CPDV>=0),
          all(covariates$unique_CPDV<=covariates$full_CPDV+1e-8))
expected <- CJ(code=codes,group=groups)
expected[,path:=file.path(root,'pdv_fits',paste0(code,'_without_',group,'.tsv'))]
if(!all(file.exists(expected$path)))stop('Missing ',sum(!file.exists(expected$path)),' PDV sensitivity fits')
pdv <- rbindlist(lapply(expected$path,fread))
pdv[,group:=omitted_group]
stopifnot(nrow(pdv)==375L,!anyDuplicated(pdv[,.(code,group)]),
          all(pdv$fit_ok),all(is.finite(pdv$PDV)))
# Match the earlier CPDV summary: baseline liability index, not an incident
# phenotype variance denominator. Do not combine CPDV and PDV algebraically.
baseline <- covariates[year==0,.(code,group,full_CPDV,unique_CPDV,group_score_share,covariate_columns)]
comparison <- merge(pdv,baseline,by=c('code','group'))
stopifnot(nrow(comparison)==375L)
fwrite(comparison,file.path(root,'disease_comparison.tsv'),sep='\t')

# Use identical disease sets and incident-case weights in all comparisons.
matched <- fread(settings$matched_diseases)
stopifnot(nrow(matched)==26L,!anyDuplicated(matched$code),all(matched$code%in%codes))
sets <- list(all_125=codes,matched_26=sort(matched$code))
weighted_covariates <- list();weighted_pdv <- list()
for(set in names(sets)) {
 selected <- sets[[set]]
 c <- covariates[code%in%selected]
 p <- pdv[code%in%selected]
 weighted_covariates[[set]] <- c[,.(n_diseases=.N,
   full_CPDV=weighted.mean(full_CPDV,n_incident),
   unique_CPDV=weighted.mean(unique_CPDV,n_incident),
   group_score_share=weighted.mean(group_score_share,n_incident)),by=.(group,year)]
 weighted_covariates[[set]][,unique_fraction_of_covariate_component:=unique_CPDV/full_CPDV]
 weighted_pdv[[set]] <- p[,.(n_diseases=.N,primary_PDV=weighted.mean(primary_PDV,n_incident),
   PDV_if_omitted=weighted.mean(PDV,n_incident),
   change_if_omitted=weighted.mean(change_if_omitted,n_incident)),by=group]
}
fwrite(rbindlist(weighted_covariates,idcol='disease_set'),file.path(root,'weighted_covariate_contributions.tsv'),sep='\t')
fwrite(rbindlist(weighted_pdv,idcol='disease_set'),file.path(root,'weighted_PDV_comparisons.tsv'),sep='\t')
writeLines(c(
 'Same 125 diseases and participants, 2923 proteins, primary age-squared terms and selected targeted-medication classes.',
 'Categorical smoking and alcohol terms are handled jointly, including all their design columns.',
 'Full CPDV=Var(fitted full covariate index)/(1+Var(index)); baseline CPDV matches the earlier covariate-only analysis.',
 'Unique group CPDV=Var(residual of fitted full index after projection on other covariates)/(1+Var(full index)).',
 'Group-score share=Var(group design columns times their full-model coefficients)/(1+Var(full index)); correlated shares are not additive.',
 'Joint smoking-and-alcohol attribution is reported separately; do not add individual unique shares to infer joint attribution.',
 'PDV omission models refit both protein/outcome projection and the corresponding liability calibration; default PDV fits are reused.',
 'PDV differences describe changes in conditional estimands and their calibration, not a causal fraction mediated by exposure.',
 'CPDV is evaluated at baseline, year 5 and year 10; it is not inserted into a prospective PDV denominator identity.',
 'Ordinary means are incident-case weighted. Fraction of the covariate component is a ratio of matched weighted means.',
 'Point estimates only, matching the previous covariate sensitivity; no SEs or significance tests inferred.'
),file.path(root,'PROVENANCE.txt'))
writeLines('125 diseases; three exposure groups; all point estimates collected',file.path(root,'COMPLETE'))
print(rbindlist(weighted_pdv,idcol='disease_set'))
