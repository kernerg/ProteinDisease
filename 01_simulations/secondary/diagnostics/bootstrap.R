library(data.table)
x<-fread('work/suppfig1_bars_oct26/replicates.tsv')
x[estimator=='bivariate_unbounded_lowrank_REML_C0_C10minusC0',estimator:='modelD_bivariate'];x[estimator=='trivariate_unbounded_lowrank_REML_C0_C5minusC0_C10minusC5',estimator:='modelD_trivariate']
x<-x[fit_ok%in%TRUE & is.finite(estimate)&is.finite(se)&se>0]
expected<-fread('work/pdv_sim_se_audit_oct26/current_calibration.tsv')
set.seed(20261026);B<-2000L;summary<-list();q<-1L
for(est in c('univariate_prevalent_excluded','modelD_bivariate','modelD_trivariate'))for(truth in c(0,.05,.2,.5)){
 z<-x[estimator==est & true_value==truth];settings<-sort(unique(z$scenario_id));sdb<-seb<-matrix(NA_real_,length(settings),B);sdpoint<-sepoint<-numeric(length(settings))
 for(j in seq_along(settings)){
  a<-z[scenario_id==settings[j]];n<-nrow(a)
  sdpoint[j]<-var(a$estimate);sepoint[j]<-mean(a$se^2)
  e<-expected[estimator==est & scenario_id==settings[j]]
  stopifnot(n==e$n_valid,abs(sqrt(sdpoint[j])-e$empirical_sd)<1e-12,abs(sqrt(sepoint[j])-e$rms_reported_se)<1e-12)
  idx<-matrix(sample.int(n,n*B,replace=TRUE),n,B);vv<-matrix(a$estimate[idx],n,B);ss<-matrix(a$se[idx]^2,n,B)
  sdb[j,]<-(colSums(vv^2)-colSums(vv)^2/n)/(n-1);seb[j,]<-colMeans(ss)
 }
 for(type in c('Empirical s.d.','RMS analytical s.e.')){
  boots<-sqrt(colMeans(if(type=='Empirical s.d.')sdb else seb));point<-sqrt(mean(if(type=='Empirical s.d.')sdpoint else sepoint))
  summary[[q]]<-data.table(estimator=est,true_value=truth,quantity=type,estimate=point,low=quantile(boots,.025),high=quantile(boots,.975),MCSE=sd(boots),n_settings=length(settings),n_valid=nrow(z),bootstrap_replicates=B);q<-q+1L
 }
}
s<-rbindlist(summary);fwrite(s,'output/suppfig1_bars_oct26/calibration_bar_summary.tsv',sep='\t')
