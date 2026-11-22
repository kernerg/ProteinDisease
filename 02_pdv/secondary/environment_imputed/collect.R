#!/usr/bin/env Rscript
# Collect all four matched designs without refitting completed comparators.
args<-commandArgs(TRUE);e<-new.env();sys.source(args[1],e);s<-e$settings
suppressPackageStartupMessages(library(data.table))
a<-readRDS(s$analysis_bundle);root<-s$output_directory
expected<-CJ(code=a$codes,definition=c('PM10','PM25'))
paths<-file.path(root,'disease_fits',paste0(expected$code,'_',expected$definition,'.tsv'));stopifnot(all(file.exists(paths)))
r<-rbindlist(lapply(paths,fread));stopifnot(nrow(r)==250L,all(r$fit_ok),all(is.finite(r$PDV)),all(r$N==31082L))
# Identical imputed bundle is used by both workflows; verify its identity.
env<-readRDS(s$environment_design);stopifnot(identical(env$source_bundle_md5,unname(tools::md5sum(s$analysis_bundle))))
comparators<-list()
for(cd in a$codes)for(design in c('full','smoking_and_alcohol')) {
 p<-file.path(s$comparator_directory,'pdv_fits',paste0(cd,'_',design,'.tsv'));stopifnot(file.exists(p))
 v<-fread(p);stopifnot(v$fit_ok,v$N==31082L)
 v[,definition:=if(design=='full')'smoking_alcohol_only'else'no_environment']
 comparators[[length(comparators)+1L]]<-v[,.(code,definition,N,n_incident,PDV,CPDV,protein_total_liability_share,fit_ok)]
}
r<-rbindlist(list(r,rbindlist(comparators)),fill=TRUE)
stopifnot(nrow(r)==500L,!anyDuplicated(r[,.(code,definition)]))
base<-r[definition=='no_environment',.(code,base_PDV=PDV,base_total_share=protein_total_liability_share)]
r<-merge(r,base,by='code');r[,`:=`(conditional_PDV_change=PDV-base_PDV,total_share_change=protein_total_liability_share-base_total_share)]
fwrite(r,file.path(root,'disease_comparison.tsv'),sep='\t')
shares<-rbindlist(lapply(file.path(root,'covariate_shares',paste0(expected$code,'_',expected$definition,'.tsv')),fread))
stopifnot(nrow(shares)==125L*2L*11L*3L,all(is.finite(shares$unique_CPDV)))
fwrite(shares,file.path(root,'environment_liability_contributions.tsv'),sep='\t')
# A finite optimizer stop does not identify liability variance in zero-case
# categories. Preserve all results and add an explicitly labeled sensitivity
# using the SAME estimable disease set for every numerator and denominator.
flags<-list()
p<-file.path(s$comparator_directory,'zero_case_categories.tsv')
if(file.exists(p)){v<-fread(p);if(nrow(v)){v[,source:='baseline'];flags[[length(flags)+1L]]<-v}}
for(p in list.files(file.path(root,'zero_case_categories'),pattern='[.]tsv$',full.names=TRUE)) {
 v<-fread(p);if(nrow(v)){v[,`:=`(code=sub('_.*','',basename(p)),source=sub('[.]tsv$','',basename(p)))];flags[[length(flags)+1L]]<-v}
}
f<-if(length(flags))rbindlist(flags,fill=TRUE)else data.table(code=character(),term=character())
excluded<-unique(f$code)
fwrite(f,file.path(root,'separation_exclusions.tsv'),sep='\t')
matched<-fread(s$matched_diseases)$code
sets<-list(all_125=a$codes,matched_26=matched,
 all_without_separation=setdiff(a$codes,excluded),matched_without_separation=setdiff(matched,excluded))
stopifnot(length(sets$all_without_separation)>0L,length(sets$matched_without_separation)>0L)
w<-list();cw<-list()
for(set in names(sets)) {
 w[[set]]<-r[code%in%sets[[set]],.(n_diseases=.N,PDV=weighted.mean(PDV,n_incident),
 protein_total_liability_share=weighted.mean(protein_total_liability_share,n_incident),
 base_total_share=weighted.mean(base_total_share,n_incident),CPDV=weighted.mean(CPDV,n_incident)),by=definition]
 # Retention is a ratio of weighted means, never a mean of disease ratios.
 w[[set]][,protein_retention:=protein_total_liability_share/base_total_share]
 cw[[set]]<-shares[code%in%sets[[set]],.(n_diseases=.N,unique_environment_liability_share=weighted.mean(unique_CPDV,n_incident),
 group_score_share=weighted.mean(group_score_share,n_incident),full_CPDV=weighted.mean(full_CPDV,n_incident)),by=.(definition,group,year)]
}
fwrite(rbindlist(w,idcol='disease_set'),file.path(root,'weighted_PDV_comparisons.tsv'),sep='\t')
fwrite(rbindlist(cw,idcol='disease_set'),file.path(root,'weighted_environment_contributions.tsv'),sep='\t')
writeLines(c('Same31082participants; same diseases/proteins; frozen outcome-independent imputation.',
 '250newfull-environmentpointfits;250matchingcomparatorsreusedfromimputedcovariaterun.',
 'CPDV and protein total shares use total baseline liability under each calibrated model; this rescaling assumes a compatible liability interpretation across models.',
 'ConditionalPDVreportedseparately; zero-case category and numerical stability audits must be reviewed before CPDV promotion.',
 'Group unique shares are partial associations, not causal effects; individual correlated shares are not additive.',
 'PM10 and PM2.5 are parallel named2010residential estimates; exact author field mapping not claimed.',
 'All-disease summaries retained; without-separation summaries exclude zero-case-category diagnoses using a common disease set across designs.',
 'Point estimates only; no new uncertainty or significance inferred.'),file.path(root,'PROVENANCE.txt'))
writeLines('All500matched-designpointestimatescollected; inspect stability diagnostics before manuscript promotion',file.path(root,'COMPLETE'))
print(rbindlist(w,idcol='disease_set'))
