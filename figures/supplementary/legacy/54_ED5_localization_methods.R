#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(scales);library(patchwork)})
args<-commandArgs(FALSE);this<-sub('^--file=','',args[grep('^--file=',args)]);HERE<-dirname(normalizePath(this));MROOT<-normalizePath(file.path(HERE,'..'));Sys.setenv(MANUSCRIPT_PACKAGE_ROOT=MROOT)
source(file.path(MROOT,'R','manuscript_config.R'));source(file.path(MROOT,'R','main_figure_style.R'))
f<-file.path(DERIVED_DIR,'ED5_localization_method_AUC_differences.tsv');sf<-file.path(NUMBER_DIR,'ED5_localization_method_AUC_summary.tsv');cf<-file.path(NUMBER_DIR,'ED5_localization_method_comparison_summary.tsv')
if(!all(file.exists(c(f,sf,cf))))stop('Missing ED5 localization-method collections.')
W<-fread(f);S<-fread(sf);C<-fread(cf)
D<-rbindlist(list(data.table(method='Global elastic net',difference=W$delta_global_enet),data.table(method='Clustered elastic net',difference=W$delta_cluster_enet)))[is.finite(difference)]
D[,method:=factor(method,levels=c('Global elastic net','Clustered elastic net'))]
lab<-C[,setNames(sprintf('BLUP higher: %d/%d',n_BLUP_higher,n_valid),comparison)]
pA<-ggplot(D,aes(method,difference,color=method))+geom_hline(yintercept=0,linetype=2,color='grey45')+
  geom_boxplot(width=.42,outlier.shape=NA,fill='grey94',color='grey35')+geom_jitter(width=.11,alpha=.50,size=1.25)+
  scale_color_manual(values=c('Global elastic net'='#D55E00','Clustered elastic net'='#009E73'),guide='none')+
  scale_y_continuous(labels=percent_format(accuracy=1))+labs(x=NULL,y='Localization AUC difference vs global BLUP')+main_figure_theme(10.8)+
  annotate('text',x=1:2,y=max(D$difference,na.rm=TRUE),label=unname(lab[levels(D$method)]),vjust=-.45,size=3.0)
pA<-main_panel_tag(pA,'a')
af<-file.path(DERIVED_DIR,'ED5_elasticnet_alpha_selection.tsv')
if(file.exists(af)){
  Q<-fread(af);pB<-ggplot(Q,aes(factor(alpha),fraction,fill=alpha==0))+geom_col(width=.72,show.legend=FALSE)+
    scale_fill_manual(values=c('TRUE'='#0072B2','FALSE'='#D55E00'))+geom_text(aes(label=percent(fraction,accuracy=.1)),vjust=-.3,fontface='bold',size=3.0)+
    scale_y_continuous(labels=percent,expand=expansion(mult=c(0,.13)))+labs(x='Selected elastic-net α',y='Disease-fold fits')+main_figure_theme(10.8);pB<-main_panel_tag(pB,'b')
  FIG<-pA|pB;fw<-10.8;fh<-4.8
}else{FIG<-pA;fw<-6.3;fh<-5.0}
dir.create(ED_DIR,recursive=TRUE,showWarnings=FALSE)
ggsave(file.path(ED_DIR,'ED5_localization_method_robustness.pdf'),FIG,width=fw,height=fh,device=cairo_pdf,bg='white')
ggsave(file.path(ED_DIR,'ED5_localization_method_robustness.png'),FIG,width=fw,height=fh,dpi=400,bg='white')
message('Wrote ',file.path(ED_DIR,'ED5_localization_method_robustness.pdf'))
