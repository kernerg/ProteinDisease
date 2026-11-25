#!/usr/bin/env Rscript
# Read the saved inputs, assemble the named panels, then save the figure.
script <- sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
source(file.path(dirname(normalizePath(script)),'common.R'))

paths <- figure_paths('s06')
# a,b: The survival comparison is paired, and uses ten-year-survivor disease
# weights in BOTH cohorts. It does not mix this weighting with the sensitivity.
x <- read_input(paths,'disease_comparison_jackknife.tsv')
stopifnot(nrow(x)==125L)
a <- identity_scatter(x,'PDV_A','PDV_B','0–5-year PDV: ten-year survivors','0–5-year PDV: five-year survivors')
w <- read_input(paths,'weighted_comparison_jackknife.tsv')[weights=='cohort_A_incident_counts']
s <- data.table(cohort=c('Ten-year survivors','Five-year survivors'),PDV=c(w$PDV_A,w$PDV_B),SE=c(w$se_A,w$se_B))
s[,cohort:=factor(cohort,levels=c('Ten-year survivors','Five-year survivors'))]
b <- ggplot(s,aes(cohort,PDV))+geom_point(colour=purple,size=3)+
 geom_errorbar(aes(ymin=PDV-1.96*SE,ymax=PDV+1.96*SE),width=.12)+percent_y()+labs(x=NULL,y='Weighted mean 0–5-year PDV')+figure_theme
# c: Preserve the archived panel-size sensitivity and disclose its design.
# Require a common disease set with successful fits in every random panel.
panels <- read_input(paths,'random_panel_point_estimates.tsv')[liability_model=='all_fixed_effects' & replicate==0]
valid <- panels[,.(valid=all(fit_ok & is.finite(estimate))),by=code][valid==TRUE,code]
stopifnot(length(valid)==124L)
panels <- panels[code%in%valid]
means <- panels[,.(PDV=weighted.mean(estimate,n_incident)),by=.(protein_count,panel_id)]
overall <- means[,.(PDV=mean(PDV)),by=protein_count]
c <- ggplot(overall,aes(factor(protein_count),PDV))+geom_col(fill=purple,width=.6)+
 geom_point(data=means,position=position_jitter(width=.08,height=0,seed=15),size=2,colour='white')+
 percent_y()+labs(x='Randomly selected proteins',y='Weighted mean 0–10-year PDV',subtitle='Retained non-medication-covariate design; 124 matched diseases')+figure_theme
save_figure(paths,6,'cohort_and_protein_coverage',list(a,b,c),height=9)
