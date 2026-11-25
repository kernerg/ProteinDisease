#!/usr/bin/env Rscript
# Read the saved inputs, assemble the named panels, then save the figure.
script <- sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
source(file.path(dirname(normalizePath(script)),'common.R'))

paths <- figure_paths('s10')
x <- read_input(paths,'protein_only_comparison.tsv');stopifnot(nrow(x)==125L)
a <- identity_scatter(x,'BLUP','HYBRID','Conventional BLUP residual-liability r²','BLUP+FE residual-liability r²')
x[,FDR_group:=ifelse(FDR<.05,'FDR < 5%','FDR ≥ 5%')]
b <- ggplot(x,aes(rank,difference))+geom_hline(yintercept=0,linetype=2,colour='grey60')+
 geom_linerange(aes(ymin=difference-1.96*SE,ymax=difference+1.96*SE),alpha=.3)+geom_point(aes(colour=FDR_group),size=1.6)+
 scale_colour_manual(values=c('FDR < 5%'=purple,'FDR ≥ 5%'='grey60'))+percent_y()+labs(x='Diseases ordered by paired difference',y='BLUP+FE minus BLUP r²')+figure_theme
# c: Same 26 diseases and clinical design for all sparse/dense comparisons.
fair <- read_input(paths,'refitted_weighted_summary.tsv')
labels <- c(baseline='Clinical',baseline_sparse='Published CZ',baseline_CZ_refit='Refitted CZ',baseline_FE_tuned='Selected FE only',baseline_HYBRID='BLUP+FE',baseline_HYBRID_recalibrated='Recalibrated BLUP+FE')
fair <- fair[method%in%names(labels)];fair[,predictor:=factor(labels[method],levels=unname(labels))]
c <- ggplot(fair,aes(predictor,estimate))+geom_point(colour=purple,size=2.5)+geom_errorbar(aes(ymin=estimate-1.96*SE,ymax=estimate+1.96*SE),width=.12)+percent_y()+labs(x='Protein score added to the same clinical predictors',y='Total-liability prediction r²')+figure_theme+theme(axis.text.x=element_text(angle=25,hjust=1))
# d: Archived no-medication baseline also omits age squared. Keep that visible.
med <- read_input(paths,'medication_free.tsv')
med[,predictor:=factor(predictor,levels=c('Clinical','Clinical + CZ','Clinical + BLUP+FE'))]
d <- ggplot(med,aes(predictor,estimate))+geom_point(colour=purple,size=2.5)+geom_errorbar(aes(ymin=estimate-1.96*SE,ymax=estimate+1.96*SE),width=.12)+percent_y()+labs(x=NULL,y='Total-liability prediction r²',subtitle='Archived design omits targeted medications AND age²')+figure_theme+theme(axis.text.x=element_text(angle=20,hjust=1))
# e: Only complete sample-size conditions; never silently include the six
# failed 25%-training fits or change the common 26-disease comparison.
size <- read_input(paths,'training_size.tsv');stopifnot(setequal(size$fraction,c(.5,.75,1)))
e <- ggplot(size,aes(fraction,estimate,colour=predictor,group=predictor))+geom_line()+geom_point(size=2)+
 geom_errorbar(aes(ymin=estimate-1.96*SE,ymax=estimate+1.96*SE),width=.015)+scale_x_continuous(breaks=c(.5,.75,1),labels=label_percent())+percent_y()+labs(x='Fraction of original training sample',y='Total-liability prediction r²')+figure_theme
save_figure(paths,10,'prediction_sensitivities',list(a,b,c,d,e),height=12)
