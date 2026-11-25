#!/usr/bin/env Rscript
# Read the saved inputs, assemble the named panels, then save the figure.
script <- sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
source(file.path(dirname(normalizePath(script)),'common.R'))

paths <- figure_paths('s04')
x <- read_input(paths,'disease_estimates.tsv')[replicate==0]
stopifnot(nrow(x)==125L)
# a-d: Each alternative is compared with its paired current-design reference.
comparisons <- list(
 c('riskset_univariate','PDV excluding prevalent cases'),
 c('unaware_transform','Covariate-unaware liability conversion'),
 c('age_only_transform','Age-only liability conversion'),
 c('PSD_constrained','PDV with PSD-constrained components'))
plots <- lapply(comparisons,function(spec)identity_scatter(x,'primary',spec[1],
 'Primary residual-liability PDV',spec[2]))
# e: Disease-level uncertainty; f: uncertainty of the weighted mean.
errors <- read_input(paths,'SEdata.tsv')
individual <- errors[type=='Disease']
plots[[5]] <- identity_scatter(individual,'SE_analytical','SE_jackknife',
 'Analytical REML standard error','Participant-jackknife standard error')
mean_errors <- errors[type!='Disease']
stopifnot(nrow(mean_errors)==1L)
mean_errors <- melt(mean_errors,measure.vars=c('SE_analytical','SE_jackknife'),variable.name='method',value.name='SE')
mean_errors[,method:=factor(method,levels=c('SE_analytical','SE_jackknife'),labels=c('Analytical REML','Participant jackknife'))]
plots[[6]] <- ggplot(mean_errors,aes(method,SE))+geom_col(fill=purple,width=.6)+percent_y(.1)+
 labs(x=NULL,y='Standard error of weighted mean PDV')+figure_theme
# g: Paired changes use shared participant deletions, not independent SEs.
differences <- read_input(paths,'BS.tsv')
differences[,method_label:=factor(label,levels=rev(label))]
plots[[7]] <- ggplot(differences,aes(method_label,difference))+
 geom_hline(yintercept=0,linetype=2,colour='grey60')+
 geom_point(colour=purple,size=2.5)+geom_errorbar(aes(ymin=difference-1.96*SE,ymax=difference+1.96*SE),width=.15)+
 coord_flip()+percent_y()+labs(x=NULL,y='Paired change in weighted mean PDV')+figure_theme
save_figure(paths,4,'statistical_robustness',plots,height=14)
