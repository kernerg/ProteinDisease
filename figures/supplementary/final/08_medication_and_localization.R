#!/usr/bin/env Rscript
# Read the saved inputs, assemble the named panels, then save the figure.
script <- sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
source(file.path(dirname(normalizePath(script)),'common.R'))

paths <- figure_paths('s08')
# a: Display saved P50 values and their reported bootstrap SEs as labels.
# We do not manufacture paired uncertainty between the archived and new fits.
earlier <- read_input(paths,'earlier.csv');current <- read_input(paths,'medication_adjusted.csv')
make_p50 <- function(x,design) x[get('ICD-10')%in%c('E11','I10'),.(code=get('ICD-10'),P50=get('P50 (proteins)'),SE=get('P50 bootstrap SE (proteins)'),design=design)]
x <- rbind(make_p50(earlier,'Without targeted medication'),make_p50(current,'Primary adjustment'))
x[,design:=factor(design,levels=c('Without targeted medication','Primary adjustment'))]
x[,disease:=ifelse(code=='E11','Type 2 diabetes','Hypertension')]
a <- ggplot(x,aes(design,P50,group=code))+geom_line(colour='grey65')+geom_point(colour=purple,size=3)+
 geom_text(aes(label=sprintf('%.0f ± %.0f',P50,SE)),vjust=-.8,size=3.4)+facet_wrap(~disease)+
 scale_y_continuous(expand=expansion(mult=c(.05,.2)))+labs(x=NULL,y='P50 (proteins; label ± bootstrap SE)')+figure_theme+theme(axis.text.x=element_text(angle=15,hjust=1))
# b: Saved fold-wise rank ranges, not invented disease-level intervals.
ranks <- read_input(paths,'ranking_transitions.tsv')[code%in%c('E11','I10')]
r <- rbindlist(lapply(seq_len(nrow(ranks)),function(i){z<-ranks[i];data.table(protein=z$earlier_leading_protein,
 design=c('Without targeted medication','Primary adjustment'),minimum=c(1,z$earlier_leader_current_min_rank),maximum=c(1,z$earlier_leader_current_max_rank))}))
r[,design:=factor(design,levels=c('Without targeted medication','Primary adjustment'))]
b <- ggplot(r,aes(design,minimum))+geom_linerange(aes(ymin=minimum,ymax=maximum),linewidth=1,colour=purple)+geom_point(colour=purple,size=2)+facet_wrap(~protein)+scale_y_log10()+labs(x=NULL,y='Rank across outer training folds')+figure_theme+theme(axis.text.x=element_text(angle=15,hjust=1))
# c: Explicit individual-drug sensitivity; this is NOT relabeled as the pooled
# primary covariate model. Both the design and uncertainty are described below.
single <- read_input(paths,'individual_drug_sensitivity.tsv')[code%in%c('E11','I10') & model%in%c('protein_only','medication_first')]
single[,design:=factor(model,levels=c('protein_only','medication_first'),labels=c('Before drug adjustment','After drug adjustment'))]
c <- ggplot(single,aes(design,leading_protein_liability))+geom_point(colour=purple,size=2.5)+
 geom_errorbar(aes(ymin=leading_protein_liability-1.96*leading_protein_liability_SE,ymax=leading_protein_liability+1.96*leading_protein_liability_SE),width=.12)+facet_wrap(~protein,scales='free_y')+percent_y()+labs(x=NULL,y='Single-protein liability contribution',subtitle='Retained individual-drug sensitivity')+figure_theme+theme(axis.text.x=element_text(angle=15,hjust=1))
# d: Counts of diseases unanimously led by CHGA or gastrin in all five folds.
count_leaders <- function(z)sum(z[['Same top protein in all five folds']]=='Yes' & toupper(z[['Consistent top protein']])%in%c('CHGA','GAST','GASTRIN'))
counts <- data.table(design=c('Without targeted medication','Primary adjustment'),count=c(count_leaders(earlier),count_leaders(current)))
stopifnot(identical(as.integer(counts$count),c(10L,3L)))
counts[,design:=factor(design,levels=c('Without targeted medication','Primary adjustment'))]
d <- ggplot(counts,aes(design,count))+geom_col(fill=purple,width=.6)+geom_text(aes(label=count),vjust=-.4)+labs(x=NULL,y='Diseases led by CHGA or gastrin')+figure_theme+theme(axis.text.x=element_text(angle=15,hjust=1))
save_figure(paths,8,'medication_and_localization',list(a,b,c,d),height=10)
