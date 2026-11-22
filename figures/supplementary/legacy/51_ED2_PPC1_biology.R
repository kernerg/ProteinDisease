#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(scales);library(patchwork);library(ggrepel)})
args <- commandArgs(trailingOnly=FALSE);this<-sub('^--file=','',args[grep('^--file=',args)]);HERE<-dirname(normalizePath(this));PACKAGE_ROOT<-normalizePath(file.path(HERE,'..'));Sys.setenv(MANUSCRIPT_PACKAGE_ROOT=PACKAGE_ROOT)
source(file.path(PACKAGE_ROOT,'R','manuscript_config.R'));source(file.path(PACKAGE_ROOT,'R','manuscript_helpers.R'));source(file.path(PACKAGE_ROOT,'R','main_figure_style.R'))
lf<-file.path(DERIVED_DIR,'ED2_PPC1_loading_rank.tsv');uf<-file.path(DERIVED_DIR,'ED2_PPC1_localization.tsv');gf<-file.path(DERIVED_DIR,'ED2_PPC1_GWAS_manhattan.tsv.gz');tf<-file.path(DERIVED_DIR,'ED2_PPC1_GWAS_chr_ticks.tsv');af<-file.path(DERIVED_DIR,'ED2_PPC1_lead_loci_pQTL.tsv')
if(!all(file.exists(c(lf,uf,gf,tf,af)))){message('ED2 figure skipped: collector outputs not available.');quit(save='no',status=0)}
L<-fread(lf);U<-fread(uf);G<-fread(gf);ticks<-fread(tf);A<-fread(af)

# a PPC1 loading architecture.
L[,group:=ifelse(extreme_mode,'PPC1 high-loading','Background')]
pA<-ggplot(L,aes(loading_rank,loading2,color=group))+geom_point(size=.55,alpha=.85)+scale_y_log10(labels=label_scientific(digits=1))+scale_color_manual(values=c('Background'=unname(MAIN_COLORS['neutral']),'PPC1 high-loading'=unname(MAIN_COLORS['protein'])),name=NULL)+labs(x='Proteins ranked by PPC1 loading²',y='PPC1 loading²')+main_figure_theme(10.7)+theme(legend.position='top')+annotate('text',x=max(L$loading_rank)*.98,y=max(L$loading2,na.rm=TRUE),label=paste0(sum(L$extreme_mode),' high-loading proteins'),hjust=1,vjust=1,size=3.2)

# b cellular localization.
ann_order<-c('Cytoplasmic','Nuclear','Secreted / extracellular','Signal peptide','Membrane','Transmembrane feature')
U[,annotation_label:=factor(as.character(annotation_label),levels=ann_order)]
pB<-ggplot(U,aes(annotation_label,fraction,fill=group))+geom_col(position=position_dodge(.72),width=.66)+geom_text(aes(label=percent(fraction,accuracy=.1)),position=position_dodge(.72),vjust=-.35,size=2.65)+scale_fill_manual(values=c('Background'=unname(MAIN_COLORS['neutral']),'PPC1 high-loading'=unname(MAIN_COLORS['protein'])),name=NULL)+scale_y_continuous(labels=percent_format(accuracy=10),expand=expansion(mult=c(0,.14)))+labs(x=NULL,y='Fraction of annotated proteins')+main_figure_theme(10.2)+theme(axis.text.x=element_text(angle=28,hjust=1),legend.position='top')

# c PPC1 Manhattan.
G[,significant:=P<5e-8];G[,chr_parity:=factor(CHR%%2)]
pC<-ggplot(G,aes(x,-log10(P)))+geom_point(aes(color=chr_parity),size=.34,alpha=.58)+geom_point(data=G[significant==TRUE],color=unname(MAIN_COLORS['protein']),size=.72,alpha=.9)+geom_hline(yintercept=-log10(5e-8),linetype=2,linewidth=.35,color='grey40')+scale_color_manual(values=c('0'='grey58','1'='grey30'),guide='none')+scale_x_continuous(breaks=ticks$x,labels=ticks$CHR)+labs(x='Chromosome',y=expression(-log[10](italic(P))))+main_figure_theme(10.2)+theme(panel.grid.major.x=element_blank())
# Label the GP6 locus from the annotated lead-locus table when present.
gp<-A[is_GP6==TRUE][order(P)]
if(nrow(gp)){gp<-gp[1]; chrrow<-G[CHR==gp$CHR]; if(nrow(chrrow)){xgp<-chrrow[which.min(abs(POS-gp$POS)),x][1]; pC<-pC+geom_point(data=data.table(x=xgp,P=gp$P),aes(x,-log10(P)),inherit.aes=FALSE,size=2.0,color=unname(MAIN_COLORS['history']))+geom_text_repel(data=data.table(x=xgp,y=-log10(gp$P),label='rs892090 / GP6'),aes(x,y,label=label),inherit.aes=FALSE,size=3.0,min.segment.length=0,segment.size=.3)}}

# d pQTL breadth across PPC1 lead loci.
D<-copy(A);D<-D[order(n_pQTL_genes,P)];if(nrow(D)>14)D<-tail(D,14);D[,locus_label:=factor(locus_label,levels=unique(locus_label))];D[,col:=ifelse(is_GP6,unname(MAIN_COLORS['protein']),unname(MAIN_COLORS['neutral']))]
pD<-ggplot(D,aes(locus_label,n_pQTL_genes))+geom_col(aes(fill=is_GP6),width=.65)+geom_text(aes(label=n_pQTL_genes),hjust=-.18,size=2.8)+coord_flip()+scale_fill_manual(values=c('FALSE'=unname(MAIN_COLORS['neutral']),'TRUE'=unname(MAIN_COLORS['protein'])),guide='none')+scale_y_continuous(expand=expansion(mult=c(0,.18)))+labs(x=NULL,y='Distinct pQTL target genes')+main_figure_theme(10.2)+theme(panel.grid.major.y=element_blank())
if(nrow(D[is_GP6==TRUE])) pD<-pD+annotate('text',x=which(levels(D$locus_label)==as.character(D[is_GP6==TRUE,locus_label][1])),y=max(D$n_pQTL_genes)*1.12,label='PF4 · PPBP · SELP',hjust=0,size=2.8,color=unname(MAIN_COLORS['protein']))

pA<-main_panel_tag(pA,'a');pB<-main_panel_tag(pB,'b');pC<-main_panel_tag(pC,'c');pD<-main_panel_tag(pD,'d')
FIG<-(pA|pB)/(pC|pD)+plot_layout(guides='collect')&theme(legend.position='top')
dir.create(ED_DIR,recursive=TRUE,showWarnings=FALSE)
ggsave(file.path(ED_DIR,'ED2_PPC1_biology.pdf'),FIG,width=13.0,height=8.8,device=cairo_pdf,bg='white')
ggsave(file.path(ED_DIR,'ED2_PPC1_biology.png'),FIG,width=13.0,height=8.8,dpi=400,bg='white')
for(nm in names(list(a=pA,b=pB,c=pC,d=pD)))ggsave(file.path(ED_DIR,paste0('ED2',nm,'_PPC1_biology.pdf')),list(a=pA,b=pB,c=pC,d=pD)[[nm]],width=6.2,height=4.2,device=cairo_pdf,bg='white')
message('Wrote ',file.path(ED_DIR,'ED2_PPC1_biology.pdf'))
