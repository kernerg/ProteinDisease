#!/usr/bin/env Rscript
# Read the saved inputs, assemble the named panels, then save the figure.
script <- sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
source(file.path(dirname(normalizePath(script)),'common.R'))

paths <- figure_paths('s07')
x <- read_input(paths,'disease_summary.tsv');stopifnot(nrow(x)==125L)
x[,rank:=frank(P50)]
a <- ggplot(x,aes(PDV,P50))+geom_point(colour=purple,alpha=.7)+percent_x()+scale_y_log10()+labs(x='Full-sample PDV',y='P50 (proteins)')+figure_theme
simulation <- read_input(paths,'SuppFig5_simulation_validation.tsv')
b <- ggplot(simulation,aes(setting,fraction,colour=method))+geom_point(position=position_dodge(.45),size=2)+
 geom_errorbar(aes(ymin=center-half,ymax=center+half),position=position_dodge(.45),width=.18)+coord_flip()+percent_y()+labs(x=NULL,y='Fraction at or above greedy-oracle P50')+figure_theme
architecture <- read_input(paths,'SuppFig5c_simulated_architecture.tsv')
c <- ggplot(architecture,aes(factor(n_causal),count,colour=quantity,shape=quantity,group=quantity))+
 geom_line()+geom_point()+facet_wrap(~generating_PDV)+scale_y_log10()+labs(x='Generating causal proteins',y='Protein count')+figure_theme
d <- ggplot(x,aes(rank,P50))+geom_linerange(aes(ymin=P50_bootstrap_low,ymax=P50_bootstrap_high),alpha=.35)+geom_point(colour=purple,size=1.3)+scale_y_log10()+labs(x='Diseases ordered by P50',y='P50 (proteins)')+figure_theme
save_figure(paths,7,'localization_validation',list(a,b,c,d),height=11)
