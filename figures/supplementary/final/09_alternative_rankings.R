#!/usr/bin/env Rscript
# Read the saved inputs, assemble the named panels, then save the figure.
script <- sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
source(file.path(dirname(normalizePath(script)),'common.R'))

paths <- figure_paths('s09')
x <- read_input(paths,'disease_summary.tsv');status <- read_input(paths,'completion.tsv')
stopifnot(sum(status$complete)==118L,all(status$complete | grepl('^(Ineligible|Excluded)',status$eligibility)))
wide <- dcast(x,code+metric~method,value.var='estimate')
p <- wide[metric=='P50'];a <- ggplot(p,aes(BLUP,global_enet))+geom_abline(linetype=2,colour='grey60')+geom_point(colour=purple)+scale_x_log10()+scale_y_log10()+labs(x='P50: BLUP ranking',y='P50: global elastic-net ranking')+figure_theme
b <- identity_scatter(wide[metric=='recovery_curve_AUC'],'BLUP','global_enet','Recovery-curve area: BLUP ranking','Recovery-curve area: global elastic-net ranking')
delta <- read_input(paths,'weighted_comparisons.tsv')
delta[,metric:=factor(metric,levels=c('P50','recovery_curve_AUC'),labels=c('P50 (proteins)','Recovery-curve area'))]
c <- ggplot(delta,aes('Global elastic net minus BLUP',difference))+geom_hline(yintercept=0,linetype=2,colour='grey60')+
 geom_point(colour=purple,size=3)+geom_errorbar(aes(ymin=difference-1.96*SE,ymax=difference+1.96*SE),width=.12)+facet_wrap(~metric,scales='free_y')+labs(x=NULL,y='Paired difference in weighted mean')+figure_theme
save_figure(paths,9,'alternative_rankings',list(a,b,c),height=9)
