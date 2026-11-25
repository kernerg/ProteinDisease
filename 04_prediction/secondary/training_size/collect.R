#!/usr/bin/env Rscript
# Collect training-size curves from frozen out-of-fold predictions.
# The full-training reference is the original Figure 4c result, not a refit.
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'), 'shared/marginal_interval_prediction.R'))
args <- commandArgs(trailingOnly=TRUE)
if(!length(args)%in%c(4L,5L))stop('Usage: collect.R analysis_bundle.rds original_clinical_root current_Fig4c.tsv output_root [all_sizes|complete_sizes_only|reported_sizes]')
a <- readRDS(args[1]);clinical <- args[2];reference <- fread(args[3]);root <- args[4]
codes <- sort(reference$code);methods <- c('baseline','baseline_HYBRID','baseline_sparse')
stopifnot(length(codes)==26L,!anyDuplicated(codes),setequal(a$group,1:50))
fractions <- c(.25,.5,.75,1)
mode <- if(length(args)==5L)args[5]else'all_sizes'
stopifnot(mode %in% c('all_sizes','complete_sizes_only','reported_sizes'))
partial <- mode=='complete_sizes_only'
if(mode=='reported_sizes')fractions<-c(.5,.75,1)
if(partial)fractions<-c(fractions[fractions<1][vapply(fractions[fractions<1],function(f)all(file.exists(file.path(root,sprintf('fraction_%02d',round(f*100)),codes,'COMPLETE'))),logical(1))],1)
stopifnot(length(fractions)>1L)
rows <- list()
for(disease_code in codes) {
 diagnoses <- a$Y[[disease_code]];y <- diagnoses[,3]-diagnoses[,1]
 for(fraction in fractions) {
  if(fraction==1) {
   object <- readRDS(file.path(clinical,'fits',disease_code,'evaluation.rds'))
   training_N <- length(y)*.8
  } else {
   directory <- file.path(root,sprintf('fraction_%02d',round(fraction*100)),disease_code)
   stopifnot(file.exists(file.path(directory,'COMPLETE')))
   object <- readRDS(file.path(directory,'evaluation.rds'))
   stopifnot(identical(as.character(object$eid),as.character(a$eid)))
   training_N <- mean(fread(file.path(directory,'outer_fold_choices.tsv'))$n_train)
  }
  stopifnot(all(object$y==y),all(methods%in%colnames(object$pred)),all(is.finite(object$pred)))
  for(deletion in 0:50) {
   retained <- deletion==0L|a$group!=deletion
   # All three scores include the clinical baseline: use total liability.
   multiplier <- marginal_interval_prediction_multiplier(
     sum(diagnoses[retained,1]), sum(y[retained]), sum(retained))
   accuracy <- drop(cor(y[retained],object$pred[retained,methods,drop=FALSE]))^2*multiplier
   if(fraction==1 && deletion==0) {
    expected <- as.numeric(unlist(reference[code==disease_code,..methods]))
    stopifnot(max(abs(accuracy-expected))<1e-10)
   }
   rows[[length(rows)+1L]] <- data.table(code=disease_code,fraction=fraction,replicate=deletion,
     method=methods,N=sum(retained),n_incident=sum(y[retained]),mean_training_N=training_N,
     R2=accuracy,marginal_multiplier=multiplier,liability_scale="total")
  }
 }
}
z <- rbindlist(rows)
stopifnot(nrow(z)==26L*length(fractions)*51L*3L,!anyDuplicated(z[,.(code,fraction,replicate,method)]),all(is.finite(z$R2)))
jk <- function(values){stopifnot(length(values)==50L,all(is.finite(values)));sqrt(49/50*sum((values-mean(values))^2))}
disease <- z[,.(estimate=R2[replicate==0],SE=jk(R2[replicate>0])),by=.(code,fraction,method)]
w <- z[,.(R2=weighted.mean(R2,n_incident),training_N=weighted.mean(mean_training_N,n_incident)),by=.(fraction,replicate,method)]
summary <- w[,.(estimate=R2[replicate==0],SE=jk(R2[replicate>0]),mean_training_N=training_N[replicate==0]),by=.(fraction,method)]
# Paired improvements versus the largest smaller training set assess remaining
# learning at the observed sample sizes; they do not identify an infinite-N limit.
comparisons <- merge(w[fraction<1],w[fraction==1,.(replicate,method,full_training=R2)],by=c('replicate','method'))
comparisons[,difference:=full_training-R2]
contrasts <- comparisons[,.(difference=difference[replicate==0],SE=jk(difference[replicate>0])),by=.(fraction,method)]
contrasts[,p:=2*pnorm(-abs(difference/SE))]
summary_root<-if(partial)file.path(root,'complete_sizes_review')else root
dir.create(summary_root,recursive=TRUE,showWarnings=FALSE)
fwrite(z,file.path(summary_root,'replicates.tsv'),sep='\t')
fwrite(disease,file.path(summary_root,'disease_estimates.tsv'),sep='\t')
fwrite(summary,file.path(summary_root,'weighted_summary.tsv'),sep='\t')
fwrite(contrasts,file.path(summary_root,'full_minus_downsampled.tsv'),sep='\t')
figure <- ggplot(summary,aes(mean_training_N,estimate,color=method,shape=method))+
 geom_line()+geom_point(size=2)+geom_errorbar(aes(ymin=estimate-SE,ymax=estimate+SE),width=200)+
 scale_y_continuous(labels=scales::label_percent())+
 labs(x='Mean participants per outer training set',y='Liability-scale prediction R²',color=NULL,shape=NULL)+
 theme_classic(base_size=12)
ggsave(file.path(summary_root,'training_size_curve.pdf'),figure,width=7,height=4.5)
writeLines(c('All training sizes use the same 26 diseases, held-out participants and marginal interval calibration.',
 'Means weighted by incident cases; paired differences recomputed within each shared deletion.',
 '50 participant-jackknife deletions; fitted predictors and seeded training subsets fixed.',
 'Conditional uncertainty excludes variation between independently sampled training sets.',
 'Full-training values reuse Figure 4c and must reproduce it to 1e-10.',
 'These curves assess observed-sample learning; no exact infinite-sample prediction estimate is inferred.'),file.path(summary_root,'COLLECTION_PROVENANCE.txt'))
if(!partial)writeLines(paste(length(codes)*(length(fractions)-1),'downsampled fits and original full-training references complete'),file.path(root,'COMPLETE'))
if(partial)writeLines(paste('Review only: complete training fractions',paste(fractions,collapse=',')),file.path(summary_root,'PARTIAL_REVIEW'))
print(summary)
