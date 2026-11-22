#!/usr/bin/env Rscript
# Collect covariate-only liability quantities independently of protein fitting.
# No protein matrix, kernel geometry or new threshold fit is needed here.
suppressPackageStartupMessages(library(data.table))
arguments<-commandArgs(TRUE);stopifnot(length(arguments)==1L)
configuration<-new.env();sys.source(arguments[1],configuration)
settings<-configuration$settings
root<-settings$output_directory
analysis<-readRDS(settings$analysis_bundle)
environment<-readRDS(settings$environment_design)
expected<-CJ(code=analysis$codes,definition=c('PM10','PM25'))
files<-file.path(root,'covariate_shares',paste0(expected$code,'_',expected$definition,'.tsv'))
stopifnot(all(file.exists(files)))
shares<-rbindlist(lapply(files,fread))
stopifnot(nrow(shares)==8250L,!anyDuplicated(shares[,.(code,definition,group,year)]),
 all(is.finite(shares$full_CPDV)),all(is.finite(shares$unique_CPDV)),
 all(shares$unique_CPDV>=0),all(shares$unique_CPDV<=shares$full_CPDV+1e-8),
 all(shares$N==31082L))

# All baseline binary-category flags were already calculated from the imputed
# design. The only added binary environmental covariate is wheat avoidance;
# check that independently for every disease before defining the sensitivity.
flags<-fread(file.path(settings$comparator_directory,'zero_case_categories.tsv'))
flags[,source:='baseline_imputed_covariates']
wheat<-environment$E[,'ENV_wheat_avoidance']
stopifnot(all(wheat%in%0:1))
extra<-list()
for(code in analysis$codes)for(level in 0:1) {
 selected<-wheat==level
 if(any(selected)&&sum(analysis$Y[[code]][selected,3])==0)extra[[length(extra)+1L]]<-data.table(code=code,term='ENV_wheat_avoidance',level=level,N=sum(selected),n_cases=0L,source='environment')
}
if(length(extra))flags<-rbindlist(list(flags,rbindlist(extra)),fill=TRUE)
fwrite(flags,file.path(root,'CPDV_separation_flags.tsv'),sep='\t')
matched<-fread(settings$matched_diseases)$code
sets<-list(all_125=analysis$codes,matched_26=matched,
 all_without_separation=setdiff(analysis$codes,flags$code),matched_without_separation=setdiff(matched,flags$code))

# Keep full fixed-effect variance, the unique environmental contribution and
# the raw environmental-score variance distinct. Correlated shares do not add.
points<-shares[group=='all_environment',.(code,definition,year,N,n_incident,full_CPDV,
 environmental_unique_CPDV=unique_CPDV,environmental_score_share=group_score_share)]
stopifnot(nrow(points)==750L)
means<-rbindlist(lapply(names(sets),function(name){
 z<-points[code%in%sets[[name]],.(n_diseases=.N,full_CPDV=weighted.mean(full_CPDV,n_incident),
 environmental_unique_CPDV=weighted.mean(environmental_unique_CPDV,n_incident),
 environmental_score_share=weighted.mean(environmental_score_share,n_incident)),by=.(definition,year)]
 z[,`:=`(disease_set=name,environment_fraction_of_covariate_component=environmental_unique_CPDV/full_CPDV)];z
}))
fwrite(points,file.path(root,'CPDV_environment_disease.tsv'),sep='\t')
fwrite(means,file.path(root,'CPDV_environment_weighted.tsv'),sep='\t')
writeLines(c('125 diseases and 31082 participants; covariate-only quantities collected independently of protein REML.',
 'Environmental unique contribution is conditional on all other primary covariates and targeted treatments.',
 'Full covariate CPDV and raw environmental-score variance reported separately; group shares are not additive.',
 paste('Zero-case-category flags affect',length(unique(flags$code)),'diseases; without-separation summaries use a common disease set.'),
 'Point estimates only; all-disease CPDV includes flagged, incompletely identified liabilities.'),file.path(root,'CPDV_COLLECTION_COMPLETE'))
print(means[year==0])
