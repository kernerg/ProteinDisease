#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(scales);library(ggrepel)})
args<-commandArgs(FALSE);this<-sub('^--file=','',args[grep('^--file=',args)]);HERE<-dirname(normalizePath(this));MROOT<-normalizePath(file.path(HERE,'..'));Sys.setenv(MANUSCRIPT_PACKAGE_ROOT=MROOT)
source(file.path(MROOT,'R','manuscript_config.R'));source(file.path(MROOT,'R','main_figure_style.R'))
f<-file.path(DERIVED_DIR,'ED4_localization_vs_PDV.tsv');sf<-file.path(NUMBER_DIR,'ED4_localization_vs_PDV_metrics.tsv')
if(!file.exists(f))stop('Missing ED4 collection: ',f);D<-fread(f);S<-fread(sf)
r<-S$pearson_r[1];p<-S$pearson_p[1]
p1<-ggplot(D,aes(PDV,P50))+geom_point(size=2.0,alpha=.70,color=unname(MAIN_COLORS['protein']))+
  scale_x_continuous(labels=percent_format(accuracy=10))+scale_y_log10(labels=comma)+
  labs(x='Full-proteome PDV',y=expression(P[50]))+main_figure_theme(11.2)+
  annotate('text',x=min(D$PDV,na.rm=TRUE),y=max(D$P50,na.rm=TRUE),hjust=0,vjust=1,
           label=sprintf('Pearson r = %.2f\nP = %.2f',r,p),size=3.5)
if('description'%in%names(D)){
  labcodes<-c('E03','E11','I10','N18','J96');Z<-D[code%in%labcodes]
  if(nrow(Z))p1<-p1+geom_text_repel(data=Z,aes(label=description),size=2.8,min.segment.length=0,segment.size=.25,max.overlaps=Inf)
}
p1<-main_panel_tag(p1,'a');dir.create(ED_DIR,recursive=TRUE,showWarnings=FALSE)
ggsave(file.path(ED_DIR,'ED4_localization_vs_PDV.pdf'),p1,width=6.4,height=5.2,device=cairo_pdf,bg='white')
ggsave(file.path(ED_DIR,'ED4_localization_vs_PDV.png'),p1,width=6.4,height=5.2,dpi=400,bg='white')
message('Wrote ',file.path(ED_DIR,'ED4_localization_vs_PDV.pdf'))
