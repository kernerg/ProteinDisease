#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if(length(args)<1L||length(args)>2L) stop('Usage: Rscript 05_plot_results.R config.R [DESIGN]')
config_file <- normalizePath(args[1]);design<-if(length(args)==2L)tolower(args[2]) else 'pilot'
e<-new.env(parent=baseenv());sys.source(config_file,envir=e);cfg<-as.list(e)
root<-file.path(cfg$SIMULATION_RP_ONESTEP_ROOT,design)
d<-fread(file.path(root,'summary','all_results.tsv'))
d<-d[valid==TRUE & family=='rp_gaussian_exact' & pdv_early==.20 & pdv_late==.20]
fdir<-file.path(root,'figures');dir.create(fdir,recursive=TRUE,showWarnings=FALSE)
out<-file.path(fdir,'rP_onestep_validation.pdf')
pdf(out,width=10,height=4.7,useDingbats=FALSE)
op<-par(mfrow=c(1,2),mar=c(4.3,4.6,2.2,1.0),las=1)
cols<-c('bounded_r_reml'='#D55E00','one_step_unbounded_r_v9'='#0072B2')
pchs<-c('bounded_r_reml'=15,'one_step_unbounded_r_v9'=16)
sm<-d[estimator%in%names(cols),.(mean=mean(estimate),se=sd(estimate)/sqrt(.N)),by=.(estimator,true_value)]
plot(NA,xlim=c(-.03,1.03),ylim=range(c(sm$mean-2*sm$se,sm$mean+2*sm$se,-.05,1.05),finite=TRUE),
     xlab=expression(paste('Generating ',r[P])),ylab=expression(paste('Mean estimated ',r[P])),main='a  Mean recovery')
abline(0,1,lty=2,col='gray55')
for(est in names(cols)) { z<-sm[estimator==est];arrows(z$true_value,z$mean-1.96*z$se,z$true_value,z$mean+1.96*z$se,
  angle=90,code=3,length=.04,col=cols[est]);points(z$true_value,z$mean,pch=pchs[est],col=cols[est],cex=1.25) }
legend('topleft',legend=c('Bounded REML','One-step unbounded'),pch=c(15,16),col=unname(cols),bty='n')

z<-d[abs(true_value-1)<1e-12 & estimator%in%names(cols)]
rng<-range(z$estimate[is.finite(z$estimate)],finite=TRUE)
hist(z[estimator=='one_step_unbounded_r_v9']$estimate,breaks=30,freq=FALSE,col=adjustcolor(cols['one_step_unbounded_r_v9'],.35),border=NA,
     xlim=rng,xlab=expression(hat(r)[P]),main='b  Generating rP = 1')
hist(z[estimator=='bounded_r_reml']$estimate,breaks=30,freq=FALSE,col=adjustcolor(cols['bounded_r_reml'],.35),border=NA,add=TRUE)
abline(v=1,lty=2,col='gray35',lwd=1.4)
mu1<-mean(z[estimator=='one_step_unbounded_r_v9']$estimate);pgt<-mean(z[estimator=='one_step_unbounded_r_v9']$estimate>1)
mtext(sprintf('one-step mean = %.4f; fraction > 1 = %.3f',mu1,pgt),side=3,line=.15,cex=.75)
legend('topleft',legend=c('One-step unbounded','Bounded REML'),fill=adjustcolor(c(cols['one_step_unbounded_r_v9'],cols['bounded_r_reml']),.35),border=NA,bty='n')
par(op);dev.off();cat('Wrote ',out,'\n',sep='')
