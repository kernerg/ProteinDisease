#!/usr/bin/env Rscript
# Read the saved inputs, assemble the named panels, then save the figure.
script <- sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
source(file.path(dirname(normalizePath(script)),'common.R'))

paths <- figure_paths('s12')
x <- read_input(paths,'aggregate_results.tsv')
groups <- c('White_British_22006','Non_British_European','South_Asian','African')
labels <- c('White British','Non-British European','South Asian','African')
x <- x[comparison_id%in%c('common_all_four_populations','matched_CZ_common_all_four_populations') & scale%in%c('observed','liability_shared_WB_sensitivity')]
stopifnot(nrow(x)==24L,all(x$n_valid==1000L))
x[,population:=factor(group,levels=rev(groups),labels=rev(labels))]
x[,comparison:=factor(comparison_id,levels=c('common_all_four_populations','matched_CZ_common_all_four_populations'),labels=c('19 common diseases','8 common CZ-matched diseases'))]
x[,score:=factor(model,levels=c('BLUP_FE','CZ'),labels=c('BLUP+FE','CZ'))]
plot_scale <- function(key,label){
 z <- x[scale==key]
 ggplot(z,aes(population,estimate,colour=score,group=score))+
 geom_point(position=position_dodge(.45),size=2.5)+geom_errorbar(aes(ymin=lower,ymax=upper),position=position_dodge(.45),width=.15)+
 facet_wrap(~comparison,ncol=1)+coord_flip()+percent_y(.1)+scale_colour_manual(values=c('BLUP+FE'=purple,'CZ'=comparison_colour))+
 labs(x=NULL,y=label)+figure_theme
}
save_figure(paths,12,'cross_population_prediction',list(plot_scale('observed','Observed-scale prediction r²'),plot_scale('liability_shared_WB_sensitivity','Residual-liability r²: shared White British calibration')),height=9)
