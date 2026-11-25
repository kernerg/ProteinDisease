#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(scales);library(patchwork);library(ggrepel)})
# Optional standalone invocation reads existing aggregate results only:
# Rscript THIS_SCRIPT DERIVED_DIR OUTPUT_DIR LABORATORY_RESULTS_DIR STYLE_R
# With no arguments, retain the original configured manuscript workflow.
plot_args <- commandArgs(trailingOnly=TRUE)
this <- sub('^--file=', '', grep('^--file=', commandArgs(), value=TRUE)[1])
HERE <- dirname(normalizePath(this))
if (length(plot_args) == 4L) {
  DERIVED_DIR <- normalizePath(plot_args[1], mustWork=TRUE)
  ED_DIR <- plot_args[2]
  laboratory_results <- normalizePath(plot_args[3], mustWork=TRUE)
  source(plot_args[4])
} else if (length(plot_args) == 0L) {
  MROOT <- normalizePath(file.path(HERE,'..'))
  Sys.setenv(MANUSCRIPT_PACKAGE_ROOT=MROOT)
  source(file.path(MROOT,'R','manuscript_config.R'))
  source(file.path(MROOT,'R','manuscript_helpers.R'))
  source(file.path(MROOT,'R','main_figure_style.R'))
  laboratory_results <- Sys.getenv('PPC_LABORATORY_RESULTS',
    file.path(DERIVED_DIR,'laboratory_matched_original_framework'))
} else {
  stop('Supply no arguments, or DERIVED_DIR OUTPUT_DIR LABORATORY_RESULTS_DIR STYLE_R.')
}

# Native PDF output on macOS avoids an optional XQuartz/Cairo dependency.
# Compute-node rendering retains the original Cairo device.
figure_pdf_device <- if (Sys.info()[['sysname']] == 'Darwin') {
  function(filename,width,height,...) grDevices::quartz(type='pdf',file=filename,width=width,height=height)
} else grDevices::cairo_pdf

# Former ED1 inputs: leading PPC measured/genetic architecture.
bf <- file.path(DERIVED_DIR,'ED1_PPC_axes_block_unique_R2.tsv')
ff <- file.path(DERIVED_DIR,'ED1_PPC_axes_total_R2.tsv')
af <- file.path(DERIVED_DIR,'ED1_PPC_axes_top_correlates.tsv')
hf <- file.path(DERIVED_DIR,'ED1_PPC_axes_SNP_h2.tsv')
# Former ED2 inputs: PPC1 biological characterization.
lf <- file.path(DERIVED_DIR,'ED2_PPC1_loading_rank.tsv')
uf <- file.path(DERIVED_DIR,'ED2_PPC1_localization.tsv')
gf <- file.path(DERIVED_DIR,'ED2_PPC1_GWAS_manhattan.tsv.gz')
tf <- file.path(DERIVED_DIR,'ED2_PPC1_GWAS_chr_ticks.tsv')
pf <- file.path(DERIVED_DIR,'ED2_PPC1_lead_loci_pQTL.tsv')
need <- c(bf,ff,af,hf,lf,uf,gf,tf,pf)
if(!all(file.exists(need))) stop('ED2 requires both leading-PPC and PPC1-biology collector outputs. Missing: ',paste(need[!file.exists(need)],collapse=', '))
B<-fread(bf);F<-fread(ff);A<-fread(af);H<-fread(hf);L<-fread(lf);U<-fread(uf);G<-fread(gf);ticks<-fread(tf);Q<-fread(pf)

# Read the seven-block reanalysis: ALL rows and total R2 come from the
# same model and common complete-case sample, with laboratory terms included.
# Do not append core-adjusted partial R2 to a unique-block decomposition.
required_lab <- file.path(laboratory_results,c('COMPLETE',
  'PPC1_PPC10_leave_one_block_out_R2.tsv','PPC1_PPC10_full_model_R2.tsv',
  'laboratory_individual_associations.tsv','original_six_block_replay.tsv'))
if (!all(file.exists(required_lab))) stop('Matched laboratory analysis is incomplete.')
replay <- fread(required_lab[5])
old_full <- merge(F[,.(PPC,full_r2)],unique(B[,.(PPC,n)]),by='PPC')
check <- merge(old_full,replay,by='PPC')
stopifnot(nrow(check)==10L,all(check$n.x==check$n.y),
          max(abs(check$full_r2-check$replayed_full_r2))<1e-8)
B <- fread(required_lab[2]); F <- fread(required_lab[3])
block_labels <- c(demographics_lifestyle='Demographic / lifestyle',
  sampling_context='Sampling context',blood_cells='Blood cells',
  serum_biomarkers='Serum biomarkers',prevalent_disease='Prevalent disease',
  genetic_ancestry='Genetic ancestry',laboratory_factors='Laboratory factors')
B[,block_label:=unname(block_labels[block])]
B[,unique_r2:=incremental_r2]
stopifnot(nrow(B)==70L,all(is.finite(B$unique_r2)),!anyNA(B$block_label))

# Panel b is an INDIVIDUAL-variable ranking, not a ranking of block R2.
# Merge the matching laboratory scan into the original complete scan and
# select its strongest two variables per PPC using the original criterion.
original_scan <- fread(file.path(DERIVED_DIR,'SuppTable_PPC_covariate_associations.tsv'))
label_map <- unique(A[,.(variable,variable_label)])
original_scan <- merge(original_scan,label_map,by='variable',all.x=TRUE)
original_scan[is.na(variable_label),variable_label:=tools::toTitleCase(tolower(gsub('_',' ',variable)))]
lab_scan <- fread(required_lab[4])
lab_scan[,variable_label:=gsub('LAB_','',variable)]
lab_scan[,variable_label:=tools::toTitleCase(tolower(gsub('_',' ',variable_label)))]
lab_labels <- c(LAB_WELL='Well position',LAB_PLATE='Shipment plate',
  LAB_BATCH='Shipment batch',LAB_COLLECTION_TO_FIRST='Collection-to-assay interval',
  LAB_COLLECTION_TO_LAST='Collection-to-last-assay interval')
lab_scan[variable %in% names(lab_labels),variable_label:=unname(lab_labels[variable])]
scans <- rbindlist(list(original_scan,lab_scan),use.names=TRUE,fill=TRUE)
scans[,block_label:=unname(block_labels[block])]
setorder(scans,PPC,-partial_r2)
A <- scans[is.finite(partial_r2),head(.SD,2L),by=PPC]
A[,rank_within_PPC:=seq_len(.N),by=PPC]

ppc_levels<-paste0('PPC',1:10)
block_levels<-c('Demographic / lifestyle','Sampling context','Blood cells','Serum biomarkers','Prevalent disease','Genetic ancestry','Laboratory factors')
B[,`:=`(PPC=factor(PPC,levels=ppc_levels),block_label=factor(block_label,levels=rev(block_levels)))]
F[,PPC:=factor(PPC,levels=ppc_levels)]
A[,PPC:=factor(PPC,levels=rev(ppc_levels))]
H[,PPC:=factor(PPC,levels=ppc_levels)]
block_cols <- c('Demographic / lifestyle'='#4C78A8','Sampling context'='#72B7B2','Blood cells'='#E45756','Serum biomarkers'='#F2CF5B','Prevalent disease'='#B279A2','Genetic ancestry'='#9D755D','Laboratory factors'='#009E73')

# a, measured correlates of PPC1-PPC10: total R2 + unique blocks.
pA1 <- ggplot(B,aes(PPC,block_label,fill=unique_r2)) +
  geom_tile(color='white',linewidth=.45) +
  geom_text(aes(label=ifelse(unique_r2>=0.004,sprintf('%.1f',100*unique_r2),'')),size=2.75,color='white') +
  scale_fill_gradient(low='#F4F1F7',high=unname(MAIN_COLORS['protein']),labels=percent_format(accuracy=1),name='Unique R²') +
  labs(x=NULL,y=NULL) + main_figure_theme(10.0) +
  theme(plot.caption=element_text(size=8,hjust=0),panel.grid=element_blank(),legend.position='bottom',legend.key.width=grid::unit(1.0,'cm'))
Fstrip<-copy(F);Fstrip[,row:='Total measured R²'];Fstrip[,row:=factor(row,levels='Total measured R²')]
pA2 <- ggplot(Fstrip,aes(PPC,row,fill=full_r2)) +
  geom_tile(color='white',linewidth=.45) +
  geom_text(aes(label=sprintf('%.1f%%',100*full_r2)),size=3.0,color='white',fontface='bold') +
  scale_fill_gradient(low='#F4F1F7',high=unname(MAIN_COLORS['protein']),limits=range(c(B$unique_r2,F$full_r2),na.rm=TRUE),guide='none') +
  labs(x=NULL,y=NULL) + main_figure_theme(10.0) + theme(panel.grid=element_blank(),axis.text.x=element_blank(),axis.ticks.x=element_blank())
pA2<-main_panel_tag(pA2,'a'); pA<-pA2/pA1+plot_layout(heights=c(.23,1))

# b, strongest individual correlates.
A[,y:=as.numeric(PPC)];A[,rank_offset:=ifelse(rank_within_PPC==1,-0.12,0.12)];A[,y_plot:=y+rank_offset]
pB <- ggplot(A,aes(partial_r2,y_plot,color=block_label)) +
  geom_segment(aes(x=0,xend=partial_r2,yend=y_plot),linewidth=.42,alpha=.55) + geom_point(size=2.35) +
  geom_text_repel(aes(label=variable_label),direction='y',hjust=0,nudge_x=max(A$partial_r2,na.rm=TRUE)*0.025,
                  size=2.55,box.padding=.14,point.padding=.08,min.segment.length=0,segment.size=.22,max.overlaps=Inf,show.legend=FALSE) +
  scale_y_continuous(breaks=seq_along(ppc_levels),labels=rev(ppc_levels),limits=c(.4,10.6)) +
  scale_x_continuous(labels=percent_format(accuracy=.1),expand=expansion(mult=c(0,.42))) +
  scale_color_manual(values=block_cols,name=NULL) + labs(x='Individual-variable partial R²',y=NULL) + main_figure_theme(9.8) +
  theme(legend.position='bottom',panel.grid.major.y=element_blank())
pB<-main_panel_tag(pB,'b')

# c, common-SNP h2 compared with ordinary proteomic variance.
pC <- ggplot(H,aes(PPC)) +
  geom_col(aes(y=proteome_variance_fraction),fill=unname(MAIN_COLORS['neutral']),width=.62) +
  geom_errorbar(aes(ymin=pmax(h2-1.96*h2_se,0),ymax=h2+1.96*h2_se),width=.12,color='grey35',linewidth=.45) +
  geom_point(aes(y=h2),size=2.6,color=unname(MAIN_COLORS['protein'])) +
  scale_y_continuous(labels=percent_format(accuracy=1),expand=expansion(mult=c(0,.10))) +
  labs(x=NULL,y='Proportion') + main_figure_theme(10.0) +
  annotate('text',x=10,y=max(c(H$h2+1.96*H$h2_se,H$proteome_variance_fraction),na.rm=TRUE),
           label='Bars: proteomic variance\nPoints: common-SNP h²',hjust=1,vjust=1,size=2.8,color='grey25')
pC<-main_panel_tag(pC,'c')

# d, PPC1 loading architecture.
L[,group:=ifelse(extreme_mode,'PPC1 high-loading','Background')]
pD<-ggplot(L,aes(loading_rank,loading2,color=group))+geom_point(size=.50,alpha=.82)+
  scale_y_log10(labels=label_scientific(digits=1))+scale_color_manual(values=c('Background'=unname(MAIN_COLORS['neutral']),'PPC1 high-loading'=unname(MAIN_COLORS['protein'])),name=NULL)+
  labs(x='Proteins ranked by PPC1 loading²',y='PPC1 loading²')+main_figure_theme(9.8)+theme(legend.position='top')+
  annotate('text',x=max(L$loading_rank)*.98,y=max(L$loading2,na.rm=TRUE),label=paste0(sum(L$extreme_mode),' high-loading proteins'),hjust=1,vjust=1,size=2.9)
pD<-main_panel_tag(pD,'d')

# e, cellular localization of the high-loading set.
ann_order<-c('Cytoplasmic','Nuclear','Secreted / extracellular','Signal peptide','Membrane','Transmembrane feature')
U[,annotation_label:=factor(as.character(annotation_label),levels=ann_order)]
pE<-ggplot(U,aes(annotation_label,fraction,fill=group))+geom_col(position=position_dodge(.72),width=.66)+
  geom_text(aes(label=percent(fraction,accuracy=.1)),position=position_dodge(.72),vjust=-.35,size=2.35)+
  scale_fill_manual(values=c('Background'=unname(MAIN_COLORS['neutral']),'PPC1 high-loading'=unname(MAIN_COLORS['protein'])),name=NULL)+
  scale_y_continuous(labels=percent_format(accuracy=10),expand=expansion(mult=c(0,.15)))+labs(x=NULL,y='Fraction of annotated proteins')+
  main_figure_theme(9.5)+theme(axis.text.x=element_text(angle=28,hjust=1),legend.position='top')
pE<-main_panel_tag(pE,'e')

# f, PPC1 GWAS Manhattan plot.
G[,significant:=P<5e-8];G[,chr_parity:=factor(CHR%%2)]
pF<-ggplot(G,aes(x,-log10(P)))+geom_point(aes(color=chr_parity),size=.31,alpha=.56)+
  geom_point(data=G[significant==TRUE],color=unname(MAIN_COLORS['protein']),size=.68,alpha=.9)+
  geom_hline(yintercept=-log10(5e-8),linetype=2,linewidth=.35,color='grey40')+
  scale_color_manual(values=c('0'='grey58','1'='grey30'),guide='none')+scale_x_continuous(breaks=ticks$x,labels=ticks$CHR)+
  labs(x='Chromosome',y=expression(-log[10](italic(P))))+main_figure_theme(9.5)+theme(panel.grid.major.x=element_blank())
gp<-Q[is_GP6==TRUE][order(P)]
if(nrow(gp)){gp<-gp[1];chrrow<-G[CHR==gp$CHR];if(nrow(chrrow)){xgp<-chrrow[which.min(abs(POS-gp$POS)),x][1];pF<-pF+
  geom_point(data=data.table(x=xgp,P=gp$P),aes(x,-log10(P)),inherit.aes=FALSE,size=1.9,color=unname(MAIN_COLORS['history']))+
  geom_text_repel(data=data.table(x=xgp,y=-log10(gp$P),label='rs892090 / GP6'),aes(x,y,label=label),inherit.aes=FALSE,size=2.75,min.segment.length=0,segment.size=.28)}}
pF<-main_panel_tag(pF,'f')

# g, breadth of pQTL associations for lead loci.
D<-copy(Q);D<-D[order(n_pQTL_genes,P)];if(nrow(D)>14)D<-tail(D,14);D[,locus_label:=factor(locus_label,levels=unique(locus_label))]
pG<-ggplot(D,aes(locus_label,n_pQTL_genes))+geom_col(aes(fill=is_GP6),width=.65)+geom_text(aes(label=n_pQTL_genes),hjust=-.18,size=2.55)+coord_flip()+
  scale_fill_manual(values=c('FALSE'=unname(MAIN_COLORS['neutral']),'TRUE'=unname(MAIN_COLORS['protein'])),guide='none')+
  scale_y_continuous(expand=expansion(mult=c(0,.20)))+labs(x=NULL,y='Proteins associated with lead locus')+main_figure_theme(9.5)+theme(panel.grid.major.y=element_blank())
if(nrow(D[is_GP6==TRUE]))pG<-pG+annotate('text',x=which(levels(D$locus_label)==as.character(D[is_GP6==TRUE,locus_label][1])),y=max(D$n_pQTL_genes)*.94,label='PF4, PPBP, SELP',hjust=1,size=2.55,color='white')
pG<-main_panel_tag(pG,'g')

# h,i: Published pQTL summary effects underlying the PPC1 interpretation.
# Representative hub signals can belong to the same genomic region; the
# 25 signals must not be described as 25 independent loci or causal variants.
hub_file <- file.path(DERIVED_DIR,'PPC1_hub_overlap.csv')
profile_file <- file.path(DERIVED_DIR,'PPC1_hub_residual_profiles.csv')
if (!all(file.exists(c(hub_file,profile_file))))
  stop('Supply the public/aggregate hub-overlap and residual-profile tables.')
hubs <- fread(hub_file)
stopifnot(nrow(hubs)==25L,all(hubs$n_all>100),sum(hubs$n_pc1>=98)==11L)
hubs[,overlap_group:=ifelse(n_pc1>=98,'PPC1-overlapping hubs','Other hubs')]
hubs[,label:=ifelse(!is.na(gene)&nzchar(gene),gene,variant)]
hubs[,label:=make.unique(label)]
hubs <- hubs[order(n_pc1)]
hubs[,label:=factor(label,levels=label)]
pH <- ggplot(hubs,aes(label,n_pc1,fill=overlap_group))+
 geom_col(width=.7)+coord_flip()+
 scale_fill_manual(values=c('PPC1-overlapping hubs'=unname(MAIN_COLORS['protein']),'Other hubs'=unname(MAIN_COLORS['neutral'])),name=NULL)+
 labs(x=NULL,y='High-loading PPC1 proteins in credible sets',subtitle='25 signals, each shared across >100 proteins')+
 main_figure_theme(10.0)+theme(legend.position='bottom')
pH <- main_panel_tag(pH,'h')
profiles <- fread(profile_file)
stopifnot(uniqueN(profiles$protein)==269L,uniqueN(profiles$hub)==11L)
# Pairwise available proteins reproduce the exploratory summary. These
# correlations are unweighted and do not correct correlated sampling error.
wide <- dcast(profiles,protein~hub,value.var='residual')
mat <- cor(as.matrix(wide[,-1]),method='spearman',use='pairwise.complete.obs')
stopifnot(abs(median(mat[upper.tri(mat)])-.10974615452109529)<1e-8)
heat <- as.data.table(as.table(mat));setnames(heat,c('hub1','hub2','rho'))
pI <- ggplot(heat,aes(hub1,hub2,fill=rho))+geom_tile(colour='white',linewidth=.35)+
 scale_fill_gradient2(low='#B76A48',mid='white',high=unname(MAIN_COLORS['protein']),limits=c(-1,1),name='Spearman rho')+
 coord_equal()+labs(x=NULL,y=NULL,subtitle='Residual protein-effect profiles; 269 sampled proteins')+
 main_figure_theme(9.5)+theme(panel.grid=element_blank(),axis.text.x=element_text(angle=45,hjust=1),legend.position='bottom')
pI <- main_panel_tag(pI,'i')
FIG <- wrap_plots(
  wrap_elements(full=pA),
  wrap_plots(pB,pC,ncol=2,widths=c(1.18,.82)),
  wrap_plots(pD,pE,ncol=2),
  wrap_plots(pF,pG,ncol=2,widths=c(1.25,.75)),
  wrap_plots(pH,pI,ncol=2,widths=c(1,1)),
  ncol=1, heights=c(1.08,1,1,1.04,1.35)
)
dir.create(ED_DIR,recursive=TRUE,showWarnings=FALSE)
ggsave(file.path(ED_DIR,'ED2_PPC_architecture_biology.pdf'),FIG,width=13.2,height=19.0,device=figure_pdf_device,bg='white')
ggsave(file.path(ED_DIR,'ED2_PPC_architecture_biology.png'),FIG,width=13.2,height=19.0,dpi=400,bg='white')
message('Wrote ',file.path(ED_DIR,'ED2_PPC_architecture_biology.pdf'))

# Current manuscript numbering: preserve the original output aliases above.
ggsave(file.path(ED_DIR,'SuppFig03_PPC_biology.pdf'),FIG,width=13.2,height=19.0,device=figure_pdf_device,bg='white')
ggsave(file.path(ED_DIR,'SuppFig03_PPC_biology.png'),FIG,width=13.2,height=19.0,dpi=150,bg='white')
