a<-commandArgs(TRUE);source(file.path(a[1],'common.R'))
suppressPackageStartupMessages({library(ggplot2);library(patchwork);library(scales)})
stopifnot(file.exists(file.path(BINARY_ROOT,'COMPLETE')))
out<-file.path(BINARY_ROOT,'figure_candidate');dir.create(out,showWarnings=FALSE)
S<-fread(file.path(BINARY_ROOT,'summary_equal_scenarios.tsv'))
us<-S[model=='protein',.(truth,estimate=mean_estimate,MCSE)]
js<-S[model=='protein_snp',.(setting,component,truth,estimate=mean_estimate,MCSE)]
js[,setting:=fifelse(grepl('P0_G0.1',setting,fixed=TRUE),'snp_only',fifelse(grepl('P0.2_G0.1',setting,fixed=TRUE),'both','protein_only'))]
stopifnot(nrow(us)==4,nrow(js)==6)
real<-file.path(ROOT,'supplementary');p<-fread(file.path(real,'protein_real_125.tsv'));g<-fread(file.path(real,'snp_real_125.tsv'));hist<-fread(file.path(real,'history_real_125.tsv'));met<-fread(file.path(real,'metabolomics_real_125.tsv'))
base<-theme_classic(base_size=12,base_family='Arial')+theme(panel.grid.major.y=element_line(color='grey93',linewidth=.3),plot.tag=element_text(face='bold',size=18),legend.position='top',plot.margin=margin(8,10,8,8))
pa<-ggplot(us,aes(factor(truth),estimate))+geom_col(fill='#673E97',width=.65)+geom_errorbar(aes(ymin=estimate-1.96*MCSE,ymax=estimate+1.96*MCSE),width=.15)+geom_point(aes(y=truth),shape=95,size=10,color='black')+scale_x_discrete(labels=c('0%','5%','20%','50%'))+scale_y_continuous(labels=label_percent(accuracy=1))+labs(x='True protein variance',y='Estimated protein variance',tag='a')+base
js[,setting:=factor(setting,levels=c('protein_only','snp_only','both'),labels=c('P=20%, G=0%','P=0%, G=10%','P=20%, G=10%'))]
pos<-position_dodge(.75)
pb<-ggplot(js,aes(setting,estimate,fill=component,group=component))+geom_col(position=pos,width=.65)+geom_errorbar(aes(ymin=estimate-1.96*MCSE,ymax=estimate+1.96*MCSE),position=pos,width=.15)+geom_point(aes(y=truth),position=pos,shape=95,size=8)+scale_fill_manual(values=c(protein='#673E97',snp='#2E8B57'),labels=c('Proteins','Common SNPs'),name=NULL)+scale_y_continuous(labels=label_percent(accuracy=1))+labs(x='True variance components',y='Estimated variance component',tag='b')+base+theme(axis.text.x=element_text(size=10))
scatter<-function(z,col,tag,xlab,ylab){corv<-cor(z$fast,z$REML);ggplot(z,aes(REML,fast))+geom_abline(slope=1,intercept=0,linetype='dashed',color='grey55')+geom_point(color=col,alpha=.7,size=1.9)+annotate('text',x=if(tag=='f')Inf else -Inf,y=Inf,label=sprintf('n = %d; r = %.3f',nrow(z),corv),hjust=if(tag=='f')1.1 else -.1,vjust=1.4,size=3.7)+scale_x_continuous(labels=label_percent(accuracy=1))+scale_y_continuous(labels=label_percent(accuracy=1))+labs(x=xlab,y=ylab,tag=tag)+base}
pc<-scatter(p,'#673E97','c','Protein PDV: bivariate REML','Protein PDV: fast method')
pd<-scatter(g,'#2E8B57','d','SNP heritability: bivariate REML','SNP heritability: fast method')
pe<-scatter(hist,'#C54D50','e','Disease-history variance: bivariate REML','Disease-history variance: fast method')
pf<-scatter(met,'#DB9900','f','Metabolomic fixed-PC variance: REML','Metabolomic PC variance:\nfast method')
F<-(pa+pb)/(pc+pd)/(pe+pf);ggsave(file.path(out,'SuppFig_fast_multimodal_validation.pdf'),F,width=11.5,height=12.8,device=cairo_pdf,bg='white');ggsave(file.path(out,'SuppFig_fast_multimodal_validation.png'),F,width=11.5,height=12.8,dpi=220,bg='white')

writeLines(c('Supplementary Figure | Binary-pipeline validation of weighted covariance-moment estimation.',
'a,b, Binary threshold-liability simulations using the real common-cohort protein and SNP kernels, including prevalent cases and 0–10-year incident cases, covariate residualization, single-modality weight learning, reuse of these weights in the joint model and estimated all-fixed-effect liability conversion. Baseline prevalence was 5%; age increased liability by 0.04 per year. Bars equally average two fixed-effect settings (additional non-age liability variance 0 or 0.25), with 100 replicates per setting. No Gaussian-outcome simulations are included. Bars show mean estimates, black marks true variance components, and error bars 95% Monte Carlo intervals for those means. Calibration failures and setting-specific bias are reported in the accompanying tables; these simulations test only the displayed protein-only and protein–SNP models, not all full-model configurations.',
'c–e, Single-modality protein, SNP and disease-history estimates versus bivariate REML in the same 125 diseases and 14,833 participants. Disease-specific single-modality working weights are carried unchanged into joint models. These comparisons assess implementation consistency; single-modality learning targets the same restricted-likelihood score equations.',
'f, Fixed-effect estimates for 27 metabolomic PCs capturing 99% of adjusted measurement variance. Equality with the corresponding least-squares/residual-REML calculation is by construction, not independent validation of a random-component estimator. All real-data estimates retain their unbounded values; dashed lines indicate equality and correlations are unweighted Pearson correlations.'),file.path(out,'SuppFig_fast_multimodal_validation_legend.txt'))
writeLines('Binary candidate only; scientific and visual review required before replacing the canonical figure.',file.path(out,'COMPLETE'))
