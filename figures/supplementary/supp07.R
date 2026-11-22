#!/usr/bin/env Rscript
# Render Supplementary Figure 7 from saved disease-level or simulation summaries.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Supply the figure input and output directories.")
input_dir <- args[[1]]
out <- args[[2]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
source("figures/supplementary/style.R", local = TRUE)
L <- fread(file.path(input_dir,'disease_summary.tsv'))
stopifnot(nrow(L)==125L,all(L$P50>0),all(L$P50_bootstrap_low>0))
L[,rank:=frank(P50)]
ct <- cor.test(L$PDV,L$P50)
sim <- fread(file.path(input_dir,'SuppFig5_simulation_validation.tsv'))
arch <- fread(file.path(input_dir,'SuppFig5c_simulated_architecture.tsv'))
pp <- list(
ggplot(L,aes(PDV,P50))+geom_point(color=purple,alpha=.7)+scale_x_continuous(labels=label_percent())+
  scale_y_log10()+labs(x='Full-sample PDV',y='P50 (proteins)',title='a  Localization and disease-component magnitude',
                      subtitle=sprintf('125 diseases; Pearson r = %.3f, p = %.2g',ct$estimate,ct$p.value))+theme,
ggplot(sim,aes(setting,fraction,color=method))+geom_point(position=position_dodge(.45),size=2)+
  geom_errorbar(aes(ymin=center-half,ymax=center+half),position=position_dodge(.45),width=.18)+coord_flip()+pct+
  labs(x=NULL,y='Fraction at or above greedy-oracle P50',color=NULL,title='b  Localization simulation validation')+theme,
ggplot(arch,aes(factor(n_causal),count,color=quantity,shape=quantity,group=quantity))+geom_line()+geom_point(size=2)+
  facet_wrap(~generating_PDV)+scale_y_log10()+labs(x='Generating causal proteins',y='Protein count',color=NULL,shape=NULL,
  title='c  Estimated and oracle localization in simulations')+theme,
ggplot(L,aes(rank,P50))+geom_linerange(aes(ymin=P50_bootstrap_low,ymax=P50_bootstrap_high),alpha=.4)+
  geom_point(color=purple,size=1.2)+scale_y_log10()+labs(x='Diseases ordered by P50',y='P50 (proteins)',
  title='d  Disease-level localization uncertainty',subtitle='Conditional shared-fold bootstrap 95% intervals')+theme)
save_grid('SuppFig07_localization_validation.pdf',pp,nrow=2,width=12,height=8)
