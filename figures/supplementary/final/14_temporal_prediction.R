#!/usr/bin/env Rscript
# Read the saved inputs, assemble the named panels, then save the figure.
script <- sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
source(file.path(dirname(normalizePath(script)),'common.R'))

paths <- figure_paths('s14')
x <- read_input(paths,'disease_gap_diagnostics.tsv');stopifnot(nrow(x)==114L)
a <- identity_scatter(x,'PDV_early','PDV_late','0–5-year full-sample PDV','5–10-year full-sample PDV')
b <- identity_scatter(x,'R2_liability_early','R2_liability_late','0–5-year prediction r²','5–10-year prediction r²')
# c: Means and uncertainty use the common disease weights, recomputed in each
# shared deletion. PDV denominators are full-sample, not fold-wise estimates.
w <- read_input(paths,'weighted_deletions.tsv')[method=='hybrid' & predictor_target==evaluation_interval]
l <- melt(w,id.vars=c('replicate','evaluation_interval'),measure.vars=c('R2_liability','PDV'),variable.name='quantity',value.name='value')
s <- l[,.(estimate=value[replicate==0],SE=jackknife_se(value[replicate>0])),by=.(evaluation_interval,quantity)]
s[,quantity:=factor(quantity,levels=c('R2_liability','PDV'),labels=c('Prediction r²','Full-sample PDV'))]
s[,interval:=factor(evaluation_interval,levels=c('early','late'),labels=c('0–5 years','5–10 years'))]
c <- ggplot(s,aes(interval,estimate))+geom_point(colour=purple,size=3)+geom_errorbar(aes(ymin=estimate-1.96*SE,ymax=estimate+1.96*SE),width=.12)+facet_wrap(~quantity,scales='free_y')+percent_y(.1)+labs(x=NULL,y='Residual-liability fraction')+figure_theme
# d: A 2x2 evaluation of frozen scores separates target-score choice from
# evaluation interval. Both scores derive from joint trivariate training fits.
t <- read_input(paths,'cross_interval_summary.tsv')[method=='hybrid']
t[,interval:=factor(evaluation_interval,levels=c('early','late'),labels=c('0–5 years','5–10 years'))]
t[,target:=factor(predictor_target,levels=c('early','late'),labels=c('Early-targeted score','Late-targeted score'))]
d <- ggplot(t,aes(interval,estimate,colour=target,group=target))+geom_line(position=position_dodge(.15))+geom_point(position=position_dodge(.15),size=2.5)+geom_errorbar(aes(ymin=estimate-1.96*SE,ymax=estimate+1.96*SE),position=position_dodge(.15),width=.1)+percent_y(.1)+labs(x='Evaluation interval',y='Residual-liability prediction r²')+figure_theme
save_figure(paths,14,'temporal_prediction',list(a,b,c,d),height=9)
