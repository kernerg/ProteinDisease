library(data.table)
args<-commandArgs(TRUE);if(length(args)!=3)stop('Usage: Rscript recompute_corrected_rP_calibration.R analytical_replicates.tsv canonical_points.tsv output_tables');out<-args[3];dir.create(out,recursive=TRUE,showWarnings=FALSE);x<-fread(args[1]);old<-fread(args[2])
stopifnot(nrow(x)==600,uniqueN(x$id)==600,all(x$status=='passed'),all(is.finite(x$SE)&x$SE>0),all(x$normalization_version=='adjusted_observed_variance_v1'))
m<-merge(x[,.(id,estimate)],old[,.(id,canonical=estimate)],by='id');stopifnot(nrow(m)==600,max(abs(m$estimate-m$canonical))<1e-8)
set.seed(20261027);B<-2000L;bars<-sums<-list()
for(v in sort(unique(x$true_r))){
 d<-x[true_r==v];stopifnot(nrow(d)==100)
 ii<-matrix(sample.int(nrow(d),nrow(d)*B,replace=TRUE),nrow=nrow(d))
 err<-matrix((d$estimate-v)[ii],nrow=nrow(d));ss<-matrix(d$SE[ii],nrow=nrow(d));boot_sd<-apply(err,2,sd);boot_rms<-sqrt(colMeans(ss^2))
 pt<-c(sd(d$estimate-v),sqrt(mean(d$SE^2)))
 bars[[as.character(v)]]<-data.table(true_r=v,quantity=c('Empirical s.d.','RMS analytical s.e.'),estimate=pt,low=c(quantile(boot_sd,.025),quantile(boot_rms,.025)),high=c(quantile(boot_sd,.975),quantile(boot_rms,.975)),n=100,B=B)
 hit<-abs(d$estimate-v)<=1.96*d$SE;ci<-binom.test(sum(hit),length(hit))$conf.int
 sums[[as.character(v)]]<-data.table(true_r=v,n=100,mean_estimate=mean(d$estimate),bias=mean(d$estimate)-v,empirical_sd=pt[1],RMS_analytical_SE=pt[2],SE_ratio=pt[2]/pt[1],n_covered=sum(hit),coverage=mean(hit),coverage_low=ci[1],coverage_high=ci[2])
}
fwrite(rbindlist(bars),file.path(out,'SuppFig1e_corrected_rP_SE_bar_summary.tsv'),sep='\t');fwrite(rbindlist(sums),file.path(out,'SuppFig1f_corrected_rP_coverage.tsv'),sep='\t');fwrite(x,file.path(out,'SuppFig1_corrected_rP_analytical_SE_replicates.tsv'),sep='\t');print(rbindlist(sums))
