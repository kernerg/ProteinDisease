#!/usr/bin/env Rscript
# Re-evaluate completed medication-free predictions and their shared bootstrap.
# Only the liability conversion changes. Published weights and fitted scores
# stay fixed. This archived clinical baseline also omitted age squared.
args <- commandArgs(TRUE)
stopifnot(length(args)==4L)
suppressPackageStartupMessages(library(data.table))
source(args[4])
source_root <- args[1]; a <- readRDS(args[2]); output <- args[3]
dir.create(output,recursive=TRUE,showWarnings=FALSE)
if(file.exists(file.path(output,'COMPLETE')))quit(save='no')
methods <- c('baseline','baseline_sparse','baseline_HYBRID')
point <- fread(file.path(source_root,'point_estimates.tsv'))[method%in%methods]
boot <- fread(file.path(source_root,'bootstrap_replicates.tsv.gz'))[method%in%methods]
codes <- sort(unique(point$code))
stopifnot(length(codes)==26L,uniqueN(boot$replicate)==1000L,
          all(c('R2_observed','n_incident')%in%names(boot)))
# Cohort, disease definitions and recorded case counts must match exactly.
calibration <- rbindlist(lapply(codes,function(code) {
 raw <- a$Y[[code]]; y <- raw[,3]-raw[,1]
 current_code <- code
 stopifnot(all(point[code==current_code]$n_incident==sum(y)),
           all(point[code==current_code]$n==length(y)))
 score <- fread(file.path(source_root,'fits',code,'crossfit_predictions.tsv.gz'))
 stopifnot(identical(as.character(score$eid),as.character(a$eid)))
 data.table(code=code,total_liability_multiplier=marginal_interval_prediction_multiplier(
   sum(raw[,1]),sum(y),length(y)))
}))
point <- merge(point,calibration,by='code')
boot <- merge(boot,calibration,by='code')
point[,R2_liability:=R2_observed*total_liability_multiplier]
boot[,R2_liability:=R2_observed*total_liability_multiplier]
point[,liability_scale:='total'];boot[,liability_scale:='total']
fwrite(point,file.path(output,'point_estimates.tsv'),sep='\t')
disease <- merge(point,boot[,.(SE=sd(R2_liability)),by=.(code,method)],by=c('code','method'))
fwrite(disease,file.path(output,'disease_summary.tsv'),sep='\t')
w <- point[,.(estimate=weighted.mean(R2_liability,n_incident)),by=method]
b <- boot[,.(estimate=weighted.mean(R2_liability,n_incident)),by=.(replicate,method)]
w <- merge(w,b[,.(SE=sd(estimate)),by=method],by='method')
fwrite(w,file.path(output,'weighted_summary.tsv'),sep='\t')
fwrite(b,file.path(output,'weighted_bootstrap.tsv'),sep='\t')
P <- dcast(point,code+n_incident~method,value.var='R2_liability')
D <- dcast(boot,code+replicate+n_incident~method,value.var='R2_liability')
contrasts <- list(BLUP_FE_minus_CZ=c('baseline_HYBRID','baseline_sparse'),
 BLUP_FE_gain=c('baseline_HYBRID','baseline'),CZ_gain=c('baseline_sparse','baseline'))
result <- rbindlist(lapply(names(contrasts),function(label) {
 pair <- contrasts[[label]]
 estimate <- weighted.mean(P[[pair[1]]]-P[[pair[2]]],P$n_incident)
 draws <- D[,.(difference=weighted.mean(get(pair[1])-get(pair[2]),n_incident)),by=replicate]
 se <- sd(draws$difference)
 data.table(contrast=label,estimate=estimate,SE=se,p=2*pnorm(-abs(estimate/se)))
}))
fwrite(result,file.path(output,'weighted_comparisons.tsv'),sep='\t')
writeLines(c('Saved medication-free native-addback predictions; no models refitted.',
 'Clinical baseline age,sex,BMI,smoking,alcohol; AGE SQUARED WAS ALSO ABSENT.',
 'Do not describe this as isolating targeted-medication adjustment alone.',
 'Common marginal interval TOTAL-liability calibration for all three scores.',
 '1000 shared participant bootstraps; fitted models and point calibration frozen.',
 'Case weights and paired contrasts recomputed within each resample.'),file.path(output,'PROVENANCE.txt'))
writeLines('Recalibration complete; retain archived-design qualification.',file.path(output,'COMPLETE'))
print(w);print(result)
