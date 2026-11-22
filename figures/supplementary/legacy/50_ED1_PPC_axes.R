#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(scales);library(patchwork);library(ggrepel)})
args <- commandArgs(trailingOnly=FALSE)
this <- sub('^--file=', '', args[grep('^--file=', args)])
HERE <- dirname(normalizePath(this)); PACKAGE_ROOT <- normalizePath(file.path(HERE,'..'))
Sys.setenv(MANUSCRIPT_PACKAGE_ROOT=PACKAGE_ROOT)
source(file.path(PACKAGE_ROOT,'R','manuscript_config.R'))
source(file.path(PACKAGE_ROOT,'R','manuscript_helpers.R'))
source(file.path(PACKAGE_ROOT,'R','main_figure_style.R'))

bf <- file.path(DERIVED_DIR,'ED1_PPC_axes_block_unique_R2.tsv')
ff <- file.path(DERIVED_DIR,'ED1_PPC_axes_total_R2.tsv')
af <- file.path(DERIVED_DIR,'ED1_PPC_axes_top_correlates.tsv')
hf <- file.path(DERIVED_DIR,'ED1_PPC_axes_SNP_h2.tsv')
if (!all(file.exists(c(bf,ff,af,hf)))) {message('ED1 figure skipped: collector outputs not available.'); quit(save='no',status=0)}
B<-fread(bf); F<-fread(ff); A<-fread(af); H<-fread(hf)
ppc_levels<-paste0('PPC',1:10)
block_levels<-c('Demographic / lifestyle','Sampling context','Blood cells','Serum biomarkers','Prevalent disease','Genetic ancestry')
B[,`:=`(PPC=factor(PPC,levels=ppc_levels),block_label=factor(block_label,levels=rev(block_levels)))]
F[,PPC:=factor(PPC,levels=ppc_levels)]
A[,PPC:=factor(PPC,levels=rev(ppc_levels))]
H[,PPC:=factor(PPC,levels=ppc_levels)]

# a: unique block contributions + total measured R2 as a separate top strip.
pA1 <- ggplot(B,aes(PPC,block_label,fill=unique_r2)) +
  geom_tile(color='white',linewidth=.45) +
  geom_text(aes(label=ifelse(unique_r2>=0.004,sprintf('%.1f',100*unique_r2),'')),size=3.0,color='white') +
  scale_fill_gradient(low='#F4F1F7',high=unname(MAIN_COLORS['protein']),labels=percent_format(accuracy=1),name='Unique R²') +
  labs(x=NULL,y=NULL) + main_figure_theme(10.6) +
  theme(panel.grid=element_blank(),legend.position='bottom',legend.key.width=grid::unit(1.05,'cm'))
Fstrip <- copy(F); Fstrip[,row:='Total measured R²']; Fstrip[,row:=factor(row,levels='Total measured R²')]
pA2 <- ggplot(Fstrip,aes(PPC,row,fill=full_r2)) +
  geom_tile(color='white',linewidth=.45) +
  geom_text(aes(label=sprintf('%.1f%%',100*full_r2)),size=3.2,color='white',fontface='bold') +
  scale_fill_gradient(low='#F4F1F7',high=unname(MAIN_COLORS['protein']),limits=range(c(B$unique_r2,F$full_r2),na.rm=TRUE),guide='none') +
  labs(x=NULL,y=NULL) + main_figure_theme(10.6) + theme(panel.grid=element_blank(),axis.text.x=element_blank(),axis.ticks.x=element_blank())
pA2 <- main_panel_tag(pA2,'a')
pA <- pA2 / pA1 + plot_layout(heights=c(.23,1))

# b: strongest two individual measured correlates for each PPC.
A[,y:=as.numeric(PPC)]
A[,rank_offset:=ifelse(rank_within_PPC==1,-0.12,0.12)]
A[,y_plot:=y+rank_offset]
block_cols <- c('Demographic / lifestyle'='#4C78A8','Sampling context'='#72B7B2','Blood cells'='#E45756','Serum biomarkers'='#F2CF5B','Prevalent disease'='#B279A2','Genetic ancestry'='#9D755D')
pB <- ggplot(A,aes(partial_r2,y_plot,color=block_label)) +
  geom_segment(aes(x=0,xend=partial_r2,yend=y_plot),linewidth=.45,alpha=.55) +
  geom_point(size=2.5) +
  geom_text_repel(aes(label=variable_label),direction='y',hjust=0,nudge_x=max(A$partial_r2,na.rm=TRUE)*0.025,
                  size=2.75,box.padding=.16,point.padding=.1,min.segment.length=0,segment.size=.25,max.overlaps=Inf,show.legend=FALSE) +
  scale_y_continuous(breaks=seq_along(ppc_levels),labels=rev(ppc_levels),limits=c(.4,10.6)) +
  scale_x_continuous(labels=percent_format(accuracy=.1),expand=expansion(mult=c(0,.38))) +
  scale_color_manual(values=block_cols,name=NULL) +
  labs(x='Individual-variable partial R²',y=NULL) + main_figure_theme(10.3) +
  theme(legend.position='bottom',panel.grid.major.y=element_blank())

# c: common-SNP heritability versus ordinary proteomic variance of each PPC.
pC <- ggplot(H,aes(PPC)) +
  geom_col(aes(y=proteome_variance_fraction),fill=unname(MAIN_COLORS['neutral']),width=.62) +
  geom_errorbar(aes(ymin=pmax(h2-1.96*h2_se,0),ymax=h2+1.96*h2_se),width=.12,color='grey35',linewidth=.45) +
  geom_point(aes(y=h2),size=2.6,color=unname(MAIN_COLORS['protein'])) +
  scale_y_continuous(labels=percent_format(accuracy=1),expand=expansion(mult=c(0,.08))) +
  labs(x=NULL,y='Proportion') + main_figure_theme(10.6) +
  annotate('text',x=10,y=max(c(H$h2+1.96*H$h2_se,H$proteome_variance_fraction),na.rm=TRUE),
           label='Bars: proteomic variance\nPoints: common-SNP h²',hjust=1,vjust=1,size=3.0,color='grey25')

pB <- main_panel_tag(pB,'b')
pC <- main_panel_tag(pC,'c')

# pA is itself a nested two-row patchwork. Wrap it as a single
# top-level element so patchwork does not flatten its two panels
# into the outer layout.
top_panel <- wrap_elements(full = pA)
bottom_panel <- wrap_plots(pB, pC, ncol = 2)

FIG <- wrap_plots(
  top_panel,
  bottom_panel,
  ncol = 1,
  heights = c(1.12, 1)
)
dir.create(ED_DIR,recursive=TRUE,showWarnings=FALSE)
ggsave(file.path(ED_DIR,'ED1_PPC_axes.pdf'),FIG,width=12.8,height=8.6,device=cairo_pdf,bg='white')
ggsave(file.path(ED_DIR,'ED1_PPC_axes.png'),FIG,width=12.8,height=8.6,dpi=400,bg='white')
ggsave(file.path(ED_DIR,'ED1a_PPC_covariate_blocks.pdf'),pA,width=12.2,height=4.2,device=cairo_pdf,bg='white')
ggsave(file.path(ED_DIR,'ED1b_PPC_top_correlates.pdf'),pB,width=7.0,height=5.0,device=cairo_pdf,bg='white')
ggsave(file.path(ED_DIR,'ED1c_PPC_SNP_h2.pdf'),pC,width=5.6,height=5.0,device=cairo_pdf,bg='white')
message('Wrote ',file.path(ED_DIR,'ED1_PPC_axes.pdf'))
