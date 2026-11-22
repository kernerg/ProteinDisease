suppressPackageStartupMessages(library(data.table))
stopifnot(file.exists('clinical_nonmed_baseline/POINTS_COMPLETE'))
source('design.R')
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'), 'shared/marginal_interval_prediction.R'))
a <- readRDS(file.path(Sys.getenv("PD_SOURCE_ROOT"), "intermediate/medications/all_disease/inputs.rds"))
members <- fread('selected_pooled_class_members.tsv',data.table=FALSE)
root <- 'clinical_nonmed_baseline'
point <- fread(file.path(root,'point_estimates.tsv'))
codes <- sort(unique(point$code))
stopifnot(length(codes)==26L)
rows <- list()
for (code in codes) {
  z <- readRDS(file.path(root,'fits',code,'evaluation.rds'))
  C <- expanded_design(a,members,code)$C
  stopifnot(nrow(C)==length(z$y),all(is.finite(z$pred)))
  for (b in 0:50) {
    keep <- which(b==0L | a$group!=b)
    # Changing the age-square centering changes only its linear-age/intercept
    # terms, so this subset design spans the deletion-specific design exactly.
    # Re-estimate the same TOTAL-liability calibration in each deletion.
    scale <- marginal_interval_prediction_multiplier(
      sum(a$Y[[code]][keep,1]), sum(z$y[keep]), length(keep))
    r2 <- drop(cor(z$y[keep],z$pred[keep,,drop=FALSE]))^2*scale
    rows[[paste(code,b)]] <- data.table(code=code,replicate=b,method=colnames(z$pred),
      R2=r2,n_incident=sum(z$y[keep]),scale=scale)
  }
}
reps <- rbindlist(rows)
stopifnot(!anyDuplicated(reps[,.(code,replicate,method)]),all(is.finite(reps$R2)))
check <- merge(reps[replicate==0],point,by=c('code','method'))
stopifnot(max(abs(check$R2-check$R2_liability))<1e-10)
fwrite(reps,file.path(root,'jackknife_replicates.tsv'),sep='\t')
jk <- function(v) {
  stopifnot(length(v)==50L,all(is.finite(v)))
  sqrt(49/50*sum((v-mean(v))^2))
}
summary <- reps[,.(estimate=R2[replicate==0],SE=jk(R2[replicate!=0])),by=.(code,method)]
fwrite(summary,file.path(root,'disease_summary.tsv'),sep='\t')
wide <- dcast(reps,code+replicate+n_incident~method,value.var='R2')
wide[,delta:=baseline_HYBRID-baseline_sparse]
paired <- wide[,.(delta=delta[replicate==0],SE=jk(delta[replicate!=0])),by=code]
paired[,p:=2*pnorm(-abs(delta/SE))]
paired[SE==0 & delta==0,p:=1]
paired[,q:=p.adjust(p,method='BH')]
T <- dcast(point,code+n_incident+scale~method,value.var='R2_liability')
T <- merge(T,paired,by='code')
T[,analysis:='expanded_clinical_baseline_first_native_addback']
fwrite(T,file.path(root,'Fig4c_baseline_augmented_liability.tsv'),sep='\t')
w <- reps[,.(R2=weighted.mean(R2,n_incident)),by=.(replicate,method)]
ws <- w[,.(estimate=R2[replicate==0],SE=jk(R2[replicate!=0])),by=method]
fwrite(ws,file.path(root,'weighted_summary.tsv'),sep='\t')
ww <- dcast(w,replicate~method,value.var='R2')
ww[,`:=`(hybrid_gain=baseline_HYBRID-baseline,sparse_gain=baseline_sparse-baseline,
          hybrid_relative_gain=(baseline_HYBRID-baseline)/baseline,
          sparse_relative_gain=(baseline_sparse-baseline)/baseline,
          hybrid_sparse_difference=baseline_HYBRID-baseline_sparse)]
weighted <- melt(ww,id.vars='replicate')[,.(estimate=value[replicate==0],
  SE=jk(value[replicate!=0])),by=variable]
weighted[,p:=2*pnorm(-abs(estimate/SE))]
fwrite(weighted,file.path(root,'weighted_comparisons.tsv'),sep='\t')
writeLines(c('50 shared participant-jackknife deletions; paired differences computed within deletions.',
 'Conditional on fitted outer-fold clinical/protein models, selected published scores and medication classes.',
 'Disease-specific liability calibration is re-estimated using the matching expanded-PDV deletion multiplier; residual observed variance and incident-case weights are recomputed after each deletion.',
 'Training, hyperparameter and medication-selection uncertainty are not included.',
 'Relative improvements use ratios of weighted means with the same diseases and weights, recomputed within each deletion.'),
 file.path(root,'UNCERTAINTY_PROVENANCE.txt'))
writeLines('26 matched diseases and 50 shared conditional jackknife deletions validated',file.path(root,'COMPLETE'))
print(ws)
print(weighted[variable=='hybrid_sparse_difference'])
