#!/usr/bin/env Rscript
# Read the saved inputs, assemble the named panels, then save the figure.
script <- sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
source(file.path(dirname(normalizePath(script)),'common.R'))

paths <- figure_paths('s05')
# a: Different adjustment designs use their own corresponding calibration.
covariates <- read_input(paths,'C.tsv')
a <- melt(covariates,id.vars=c('code','default_PDV'),measure.vars=c('non_medication_PDV','no_covariate_PDV'),variable.name='design',value.name='alternative')
a[,design:=factor(design,levels=c('no_covariate_PDV','non_medication_PDV'),labels=c('No covariates','Non-medication covariates'))]
a <- identity_scatter(a,'default_PDV','alternative','Primary residual-liability PDV','Alternative-design PDV')+facet_wrap(~design)
# b: Examples illustrate how clinical and medication adjustment differ.
examples <- read_input(paths,'examples.tsv')[code%in%c('E66','E11')]
b <- melt(examples,id.vars=c('code','disease'),measure.vars=c('no_covariate_PDV','non_medication_PDV','default_PDV'),variable.name='design',value.name='PDV')
b[,design:=factor(design,levels=c('no_covariate_PDV','non_medication_PDV','default_PDV'),labels=c('None','Non-medication','Primary'))]
b <- ggplot(b,aes(design,PDV,group=code))+geom_line(colour='grey65')+geom_point(colour=purple,size=2.5)+facet_wrap(~disease)+percent_y()+labs(x='Covariate adjustment',y='Liability-scale PDV')+figure_theme
# c,d: Use the SAME 122 diseases and fixed case weights in both conditions.
# These are point estimates; no environmental jackknife SE was computed.
environment <- read_input(paths,'weighted_PDV_comparisons.tsv')[disease_set=='all_without_separation' & definition%in%c('smoking_alcohol_only','PM10')]
stopifnot(nrow(environment)==2L)
environment[,design:=factor(definition,levels=c('smoking_alcohol_only','PM10'),labels=c('Primary covariates','+ Environmental factors'))]
c <- ggplot(environment,aes(design,CPDV))+geom_point(colour=clinical_colour,size=3)+percent_y(.1)+labs(x=NULL,y='Covariate share of total liability')+figure_theme+theme(axis.text.x=element_text(angle=15,hjust=1))
d <- ggplot(environment,aes(design,protein_total_liability_share))+geom_point(colour=purple,size=3)+percent_y(.1)+labs(x=NULL,y='Protein share of total liability')+figure_theme+theme(axis.text.x=element_text(angle=15,hjust=1))
# e: The biomarker comparison uses identical complete-case participants within
# each disease. Total-liability shares are model-based rescalings of PDV.
biomarkers <- read_input(paths,'biomarker_disease_summary.tsv')[metric=='protein_total_liability']
biomarkers[,design:=factor(design,levels=c('primary','biomarker_linear','biomarker_spline'),labels=c('Primary','+ Biomarker','+ Biomarker spline'))]
biomarkers[,disease:=ifelse(code=='E11','Type 2 diabetes: HbA1c','Chronic kidney disease: eGFR')]
e <- ggplot(biomarkers,aes(design,estimate))+geom_point(colour=purple,size=2.5)+
 geom_errorbar(aes(ymin=estimate-1.96*SE,ymax=estimate+1.96*SE),width=.12)+facet_wrap(~disease)+percent_y()+
 labs(x=NULL,y='Protein share of total liability')+figure_theme+theme(axis.text.x=element_text(angle=20,hjust=1))
save_figure(paths,5,'clinical_environmental_adjustment',list(a,b,c,d,e),height=12)
