library(data.table)
root<-'06_temporal/secondary/interval_prediction'
stopifnot(file.exists(file.path(root,'UNIT_TESTS_COMPLETE')))
codes<-readLines(file.path(root,'pilot_codes.txt'))
for(cd in codes){
 o<-readRDS(file.path(root,'summaries',paste0(cd,'_paired_predictions.rds')))
 s<-fread(file.path(root,'summaries',paste0(cd,'.tsv')))
 stopifnot(nrow(s)==8L,nrow(o$C)==31082L,all(is.finite(s$R2_liability)),all(s$liability_scale>0),
  all(vapply(o$predictions,function(z)all(is.finite(z)),logical(1))),all(c('AGE','AGE2')%in%colnames(o$C)))
 for(w in c('early','late')){
  f<-readRDS(file.path(root,'fits',cd,w,'fold_covariance_components.rds'))
  stopifnot(length(f)==5L,all(vapply(f,function(z)isTRUE(z$full$fit_ok)&&isTRUE(z$hybrid$fit_ok),logical(1))))
 }
}
writeLines('Three expanded-design pilots: all folds, both intervals, valid joint fits and held-out scores complete',file.path(root,'PILOT_VALIDATED'))
