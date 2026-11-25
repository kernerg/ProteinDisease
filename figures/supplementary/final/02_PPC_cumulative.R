#!/usr/bin/env Rscript
# Read the saved inputs, assemble the named panels, then save the figure.
script <- sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
source(file.path(dirname(normalizePath(script)),'common.R'))

paths <- figure_paths('s02')
# Recalculate cumulative summaries from the already generated shared deletions.
x <- read_input(paths,'SuppFig02_PPC_replicates.tsv')
stopifnot(setequal(x$replicate,0:50))
s <- x[,.(fraction=fraction[replicate==0],SE=jackknife_se(fraction[replicate>0])),by=.(last_PPC,quantity)]
a <- ggplot(s,aes(last_PPC,fraction,colour=quantity,shape=quantity))+
 geom_line()+geom_point(size=2.5)+geom_errorbar(aes(ymin=fraction-SE,ymax=fraction+SE),width=.15)+
 scale_x_continuous(breaks=2:10,labels=paste0('2–',2:10))+percent_y()+
 # Keep the saved quantity names; only shorten their displayed legend labels.
 scale_colour_manual(values=c('Proteomic variance'=clinical_colour,'Disease-associated component'=purple),
                     labels=c('Disease-associated component'='PDV','Proteomic variance'='Proteomic variance'))+
 scale_shape_discrete(labels=c('Disease-associated component'='PDV','Proteomic variance'='Proteomic variance'))+
 labs(x='Included PPCs (PPC1 excluded)',y='Cumulative fraction')+figure_theme
# This figure has one panel; suppress the automatic panel letter.
save_figure(paths,2,'PPC_cumulative',list(a),width=8,height=5.5,ncol=1,tag_levels=NULL)
