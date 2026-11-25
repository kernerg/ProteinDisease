#!/usr/bin/env Rscript
# Read the saved inputs, assemble the named panels, then save the figure.
script <- sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
source(file.path(dirname(normalizePath(script)),'common.R'))

paths <- figure_paths('s13')
# These controls are retained from the PREVIOUS covariate design. They must
# not be relabeled as numerical replay of the current joint-modality models.
single <- read_input(paths,'unimodal_gaussian_summary.tsv')
a <- ggplot(single,aes(factor(truth),estimate))+geom_col(fill=purple,width=.65)+geom_errorbar(aes(ymin=estimate-1.96*MCSE,ymax=estimate+1.96*MCSE),width=.12)+geom_point(aes(y=truth),shape=95,size=9)+percent_y()+labs(x='Generating protein variance',y='Estimated variance')+figure_theme
joint <- read_input(paths,'bimodal_gaussian_summary.tsv')
joint[,setting:=factor(setting,levels=c('protein_only','snp_only','both'),labels=c('Protein only','SNP only','Both'))]
b <- ggplot(joint,aes(setting,estimate,fill=component,group=component))+geom_col(position=position_dodge(.75),width=.65)+geom_errorbar(aes(ymin=estimate-1.96*MCSE,ymax=estimate+1.96*MCSE),position=position_dodge(.75),width=.12)+geom_point(aes(y=truth),position=position_dodge(.75),shape=95,size=8)+scale_fill_manual(values=c(protein=purple,snp='#2E8B57'),labels=c('Proteins','Common SNPs'))+percent_y()+labs(x='Generating protein/SNP components',y='Estimated variance')+figure_theme+theme(axis.text.x=element_text(angle=15,hjust=1))
plots <- list(a,b)
for(modality in c('protein','snp','history','metabolomics')){
 z <- read_input(paths,paste0(modality,'_real_125.tsv'));stopifnot(nrow(z)==125)
 plots[[length(plots)+1L]] <- identity_scatter(z,'REML','fast',paste(modality,'component: REML'),paste(modality,'component: moments'))+
 labs(subtitle=sprintf('Retained prior design; Pearson r = %.3f',cor(z$REML,z$fast)))
}
save_figure(paths,13,'moment_validation',plots,height=12)
