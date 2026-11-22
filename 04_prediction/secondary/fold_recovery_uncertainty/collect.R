#!/usr/bin/env Rscript
# Conditional uncertainty of the fold-wise PDV denominator and prediction recovery.
# Resample the five held-out folds jointly across diseases. This is the same
# fold-resampling unit used for localization, not a participant jackknife.
# Models and liability calibration stay fixed; no protein model is refitted.
args <- commandArgs(TRUE)
stopifnot(length(args)==4L)
suppressPackageStartupMessages(library(data.table))
study <- args[1]; organized <- args[2]; bundle <- readRDS(args[3]); out <- args[4]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
if(file.exists(file.path(out,'COMPLETE')))quit(save='no')
reference <- fread(file.path(organized,'03_localization/primary/summary/disease_summary.tsv'))
calibrations <- fread(file.path(out,'fig4b_reference.tsv'))
# The portable input below can instead be staged from the checked Figure4b input.
stopifnot(nrow(calibrations)==125L, !anyDuplicated(calibrations$code))
set.seed(20261119)
B <- 1000L
# Shared multiplicities preserve cross-disease covariance in each resample.
counts <- t(vapply(seq_len(B),function(i)tabulate(sample.int(5,5,TRUE),5),integer(5)))
rows <- list()
for(code in bundle$codes) {
 obj <- readRDS(file.path(study,'04_prediction/primary/crossfit/model_inputs',code,'baseline_incident_C0_C10.rds'))
 scores <- fread(file.path(study,'04_prediction/primary/crossfit/fits',code,'crossfit_predictions.tsv.gz'),colClasses=list(character='eid'))
 stopifnot(identical(as.character(obj$eid),scores$eid),identical(as.integer(obj$fold),as.integer(scores$fold)))
 fold <- as.integer(obj$fold); y <- obj$D0_10; C <- obj$C
 M <- cbind(C,y=y,score=scores$score_hybrid); q <- ncol(C)
 crossproducts <- lapply(1:5,function(f)crossprod(M[fold==f,,drop=FALSE]))
 cases <- vapply(1:5,function(f)sum(y[fold==f]),numeric(1))
 held <- fread(file.path(study,'03_localization/primary/disease_fits',code,'full_proteome_heldout_fits.tsv'))
 held <- held[match(1:5,fold)]
 current_code <- code
 expected <- calibrations[code==current_code]
 stopifnot(nrow(expected)==1L,nrow(held)==5L,all(held$fit_ok))
 # Match exactly the full-panel calibration used for the manuscript's fold-wise
 # PDV. Its liability factor remains fixed in this conditional fold bootstrap.
 held_PDV <- held$Vp_full_heldout_obs * expected$PDV_heldout_0to10 / mean(held$Vp_full_heldout_obs)
 evaluate <- function(multiplicity,replicate) {
  G <- Reduce('+',Map(function(g,w)g*w,crossproducts,multiplicity))
  A <- G[seq_len(q),seq_len(q),drop=FALSE]
  E <- eigen(A,symmetric=TRUE); keep <- E$values>max(E$values)*1e-12
  inverse <- tcrossprod(sweep(E$vectors[,keep,drop=FALSE],2,sqrt(E$values[keep]),'/'))
  cross <- G[seq_len(q),q+1:2,drop=FALSE]
  V <- G[q+1:2,q+1:2,drop=FALSE]-t(cross)%*%inverse%*%cross
  r2 <- if(V[2,2]<=1e-20)0 else V[1,2]^2/(V[1,1]*V[2,2])*obj$liability_scale
  data.table(code=code,replicate=replicate,n_incident=sum(cases*multiplicity),
             R2=r2,fold_PDV=sum(held_PDV*multiplicity)/sum(multiplicity))
 }
 point <- evaluate(rep(1,5),0L)
 stopifnot(abs(point$R2-expected$R2)<1e-9,abs(point$fold_PDV-expected$PDV_heldout_0to10)<1e-12)
 rows[[code]] <- rbindlist(c(list(point),lapply(seq_len(B),function(b)evaluate(counts[b,],b))))
 message('Collected fold uncertainty: ',code)
}
z <- rbindlist(rows)
fwrite(z,file.path(out,'replicates.tsv'),sep='\t')
disease <- z[,.(fold_PDV=fold_PDV[replicate==0],fold_PDV_SE=sd(fold_PDV[replicate>0]),
 R2=R2[replicate==0],conditional_fold_bootstrap_R2_SE=sd(R2[replicate>0])),by=code]
fwrite(disease,file.path(out,'disease_summary.tsv'),sep='\t')
w <- z[,.(mean_R2=weighted.mean(R2,n_incident),mean_fold_PDV=weighted.mean(fold_PDV,n_incident)),by=replicate]
w[,recovery:=mean_R2/mean_fold_PDV]
stopifnot(nrow(w)==B+1L,all(is.finite(w$recovery)))
fwrite(w,file.path(out,'weighted_replicates.tsv'),sep='\t')
summary <- w[,.(recovery=recovery[replicate==0],recovery_SE=sd(recovery[replicate>0]),
  mean_R2=mean_R2[replicate==0],mean_fold_PDV=mean_fold_PDV[replicate==0])]
fwrite(summary,file.path(out,'weighted_summary.tsv'),sep='\t')
fwrite(disease[code%in%c('E03','J96')],file.path(out,'manuscript_examples.tsv'),sep='\t')
writeLines(c('1000 shared bootstrap resamples of five held-out folds.',
 'Conditional on frozen protein models, selected covariates and full-cohort liability calibration.',
 'Recovery is the ratio of weighted means, with common diseases and recomputed case weights.',
 'Includes fold-wise denominator variability; does not include retraining or calibration uncertainty.',
 'Five resampling units limit precision; do not describe these SEs as participant-jackknife SEs.'),file.path(out,'PROVENANCE.txt'))
writeLines('complete',file.path(out,'COMPLETE'))
print(summary);print(disease[code%in%c('E03','J96')])
