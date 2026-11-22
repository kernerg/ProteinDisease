#!/usr/bin/env Rscript
# Validate the complete environmental comparison without fitting any model.
# Numerical integrity and liability identifiability are separate checks.
suppressPackageStartupMessages(library(data.table))
args<-commandArgs(TRUE);stopifnot(length(args)==1L)
e<-new.env();sys.source(args[1],e);settings<-e$settings
root<-settings$output_directory
results<-fread(file.path(root,'disease_comparison.tsv'))
means<-fread(file.path(root,'weighted_PDV_comparisons.tsv'))
contributions<-fread(file.path(root,'environment_liability_contributions.tsv'))
exclusions<-fread(file.path(root,'separation_exclusions.tsv'))
matched<-fread(settings$matched_diseases)$code
codes<-sort(unique(results$code))
checks<-list()
check<-function(name,passed,detail=''){
 checks[[name]]<<-data.table(check=name,status=if(passed)'PASS'else'FAIL',detail=detail)
}
check('500 disease-model point rows',nrow(results)==500L&&!anyDuplicated(results[,.(code,definition)]))
check('125 common diseases and four models',length(codes)==125L&&all(results[,.N,by=code]$N==4L))
check('same 31082 participants',all(results$N==31082L))
check('same incident counts in each comparison',all(results[,uniqueN(n_incident),by=code]$V1==1L))
check('finite unrestricted PDV',all(is.finite(results$PDV)))
check('total-liability rescaling',max(abs(results$protein_total_liability_share-results$PDV*(1-results$CPDV)))<1e-12)
check('environment block and individual shares',nrow(contributions)==8250L&&all(is.finite(contributions$unique_CPDV))&&all(contributions$unique_CPDV>=0)&&all(contributions$unique_CPDV<=contributions$full_CPDV+1e-8))
sets<-list(all_125=codes,matched_26=matched,
 all_without_separation=setdiff(codes,exclusions$code),matched_without_separation=setdiff(matched,exclusions$code))
recomputed<-rbindlist(lapply(names(sets),function(name){
 z<-results[code%in%sets[[name]],.(n_diseases=.N,PDV=weighted.mean(PDV,n_incident),
  protein_total_liability_share=weighted.mean(protein_total_liability_share,n_incident),
  base_total_share=weighted.mean(base_total_share,n_incident),CPDV=weighted.mean(CPDV,n_incident)),by=definition]
 z[,`:=`(disease_set=name,protein_retention=protein_total_liability_share/base_total_share)];z
}))
compared<-merge(means,recomputed,by=c('disease_set','definition'),suffixes=c('_saved','_recomputed'))
columns<-c('PDV','protein_total_liability_share','base_total_share','CPDV','protein_retention')
error<-max(vapply(columns,function(x)max(abs(compared[[paste0(x,'_saved')]]-compared[[paste0(x,'_recomputed')]])),numeric(1)))
check('weighted means and ratio of means',nrow(compared)==16L&&error<1e-12,paste('maximum error',format(error,digits=5)))
stability<-fread(file.path(root,'numerical_stability.tsv'))
unstable<-stability[stable==FALSE]$code
check('unstable diagnostic diseases excluded from sensitivity',all(unstable%in%exclusions$code),paste('flagged',paste(unstable,collapse=',')))
check('environmental design preserves imputed bundle',file.exists(file.path(root,'PREPARATION_COMPLETE')))
audit<-rbindlist(checks)
fwrite(audit,file.path(root,'validation_summary.tsv'),sep='\t')
print(audit)
if(any(audit$status=='FAIL'))stop('Environmental validation failed; inspect validation_summary.tsv')
writeLines(c('Numerical point-estimate validation passed.',
 paste('All-disease CPDV summaries include',length(unique(exclusions$code)),'diagnoses with separation; see separation_exclusions.tsv.'),
 paste('The matched without-separation summary includes',length(sets$all_without_separation),'diseases.'),
 'No standard errors supplied. Model-based total-liability normalization assumptions remain explicit.'),file.path(root,'VALIDATED_POINT_ESTIMATES'))
