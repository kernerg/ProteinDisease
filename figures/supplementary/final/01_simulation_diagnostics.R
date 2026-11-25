#!/usr/bin/env Rscript
# Read the saved inputs, assemble the named panels, then save the figure.
script <- sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
source(file.path(dirname(normalizePath(script)),'common.R'))

# Larger typography is local to this figure; other supplementary figures retain their style.
figure_theme <- figure_theme + theme(
 text=element_text(size=16),axis.title=element_text(size=16),
 axis.text=element_text(size=14),legend.text=element_text(size=12),
 strip.text=element_text(size=16),plot.tag=element_text(size=20,face='bold'))
paths <- figure_paths('s01')
# a: Selection-induced dependence, using the original simulation replicates.
selection <- read_input(paths,'ED1a_selection_induced_dependence.tsv')
a <- ggplot(selection,aes(cor_GE_selected,100*bias,colour=analysis))+
 geom_hline(yintercept=0,linetype=2,colour='grey60')+geom_point(size=1,alpha=.35)+scale_colour_manual(values=c('Binary disease + liability transformation'='#D89000','Continuous latent liability'='#31859B'))+
 labs(x='Protein–residual correlation after selection',y='PDV bias: Estimate − true (%)')+figure_theme+guides(colour=guide_legend(nrow=1))+
 theme(legend.text=element_text(size=9),legend.key.width=grid::unit(.35,'cm'),
       legend.spacing.x=grid::unit(.08,'cm'))
# b: Agreement of the two estimators in SIMULATIONS, not empirical diseases.
agreement <- read_input(paths,'ED1b_bivariate_vs_trivariate_PDV.tsv')
b <- identity_scatter(agreement,'biv','tri','Bivariate REML PDV','Trivariate REML PDV')
# c,d: Empirical standard deviation versus root-mean-square analytical SE.
# Their intervals describe Monte Carlo uncertainty, not participant uncertainty.
pdv <- read_input(paths,'SuppFig1c_analytical_SE_bar_summary.tsv')
pdv[,true_pdv:=factor(true_value)]
c <- ggplot(pdv,aes(true_pdv,estimate,fill=method,alpha=quantity,
 group=interaction(method,quantity)))+geom_col(position=position_dodge(.85))+
 geom_errorbar(aes(ymin=low,ymax=high),position=position_dodge(.85),width=.15)+
 percent_y()+scale_fill_manual(values=c('Univariate'='#D89000','Bivariate'='#31859B','Trivariate'='#2E8B57'))+scale_alpha_manual(values=c(.45,1))+
 labs(x='True PDV',y='PDV uncertainty')+figure_theme+
 guides(fill=guide_legend(nrow=1,order=2),alpha=guide_legend(nrow=1,order=1))+
 theme(legend.box='horizontal',legend.text=element_text(size=9),
       legend.key.width=grid::unit(.35,'cm'),legend.spacing.x=grid::unit(.08,'cm'),
       legend.box.spacing=grid::unit(0,'cm'),legend.margin=margin(0,0,0,0))
rp <- read_input(paths,'SuppFig1e_corrected_rP_SE_bar_summary.tsv')
d <- ggplot(rp,aes(factor(true_r),estimate,fill=quantity))+
 geom_col(position=position_dodge(.7),width=.65)+
 geom_errorbar(aes(ymin=low,ymax=high),position=position_dodge(.7),width=.15)+
 scale_fill_manual(values=c(clinical_colour,purple))+
 labs(x='True proteomic correlation',y='Correlation uncertainty')+figure_theme
save_figure(paths,1,'simulation_diagnostics',list(a,b,c,d),height=10)
