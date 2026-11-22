#!/usr/bin/env Rscript
# Render Supplementary Figure 10 from saved disease-level or simulation summaries.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Supply the figure input and output directories.")
input_dir <- args[[1]]
out <- args[[2]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
source("figures/supplementary/style.R", local = TRUE)
s <- fread(file.path(input_dir,'disease_summary.tsv'))
z <- dcast(s,code~method,value.var='estimate')
q <- fread(file.path(input_dir,'paired_BLUP_tests.tsv'))
D <- merge(z,q,by='code')
stopifnot(nrow(D)==125L,max(abs(D$HYBRID-D$BLUP-D$difference))<1e-10)
D[,rank:=frank(difference,ties.method='first')]
D[,FDR_group:=ifelse(FDR<.05,'FDR < 5%','FDR >= 5%')]
fwrite(D,file.path(out,'SuppFig10_source.tsv'),sep='\t')
p1 <- ggplot(D,aes(BLUP,HYBRID))+geom_abline(linetype=2,color='grey60')+
  geom_point(color=purple,alpha=.7)+scale_x_continuous(labels=label_percent())+pct+
  labs(x='Conventional BLUP prediction R-squared',y='BLUP+FE prediction R-squared',title='a  Protein-only prediction across 125 diseases')+theme
p2 <- ggplot(D,aes(rank,difference))+geom_hline(yintercept=0,linetype=2,color='grey60')+
  geom_linerange(aes(ymin=difference-1.96*SE,ymax=difference+1.96*SE),alpha=.3)+
  geom_point(aes(color=FDR_group),size=1.4)+scale_color_manual(values=c(purple,'grey50'))+pct+
  labs(x='Diseases ordered by paired difference',y='BLUP+FE minus BLUP R-squared',color=NULL,
       title='b  Paired differences',subtitle='Conditional participant-jackknife 95% intervals')+theme
save_grid('SuppFig10_BLUP_FE_vs_BLUP.pdf',list(p1,p2),width=11,height=4.6)
