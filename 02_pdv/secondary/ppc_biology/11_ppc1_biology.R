#!/usr/bin/env Rscript
# Biological characterization of the current natural PPC1.  The key Extended
# Data output is the comparison of high-loading proteins with the rest of the
# assayed proteome for secretion/cytoplasmic/membrane/nuclear annotations.
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(mclust);library(scales)})
a<-commandArgs(TRUE);if(length(a)!=1)stop('Usage: Rscript 11_ppc1_biology.R config.R');e<-new.env(parent=baseenv());sys.source(normalizePath(a[1]),envir=e);cfg<-as.list(e);source(file.path(cfg$ANNEX_DIR,'R','annex_helpers.R'));annex_compute_node()
pca<-readRDS(file.path(cfg$INPUT_BUILD_ROOT,'02_natural_ppcs','PCA_normalized_unresidualized.rds'));loading<-pca$loadings[,1];dt<-data.table(protein=names(loading),loading=as.numeric(loading));dt[,`:=`(loading2=loading^2,log10_loading2=log10(pmax(loading^2,.Machine$double.xmin)))]
# Historical PPC1 rule: two-component mixture when the high-loading mode is a
# minority; otherwise use the top decile.  This makes the definition explicit
# and reproducible rather than choosing an arbitrary number of proteins.
setorder(dt,-loading2,protein)
dt[,cumulative_loading2_fraction:=cumsum(loading2)/sum(loading2)]
k50<-which(dt$cumulative_loading2_fraction>=.5)[1]
cutoff<-dt$loading2[k50]
dt[,extreme_mode:=loading2>=cutoff]
method<-'minimum_ranked_set_reaching_50_percent_squared_loadings_including_ties'

outdir<-file.path(cfg$ANNEX_PPC1_BIOLOGY_ROOT,'analysis');dir.create(outdir,recursive=TRUE,showWarnings=FALSE);fwrite(dt,file.path(outdir,'PPC1_loading_extreme_assignment.tsv'),sep='\t')
uni_file<-file.path(cfg$ANNEX_PPC1_BIOLOGY_ROOT,'uniprot','uniprot_localization_per_protein.tsv');annex_need(uni_file);u<-fread(uni_file);x<-merge(dt,u,by='protein',all.x=TRUE);x[,group:=ifelse(extreme_mode,'PPC1 high-loading','Background')]
cols<-c('has_signal_peptide','loc_secreted','loc_cytoplasmic','loc_nuclear','loc_membrane','has_transmembrane');labs<-c(has_signal_peptide='Signal peptide',loc_secreted='Secreted / extracellular',loc_cytoplasmic='Cytoplasmic',loc_nuclear='Nuclear',loc_membrane='Membrane',has_transmembrane='Transmembrane feature')
fracdt<-rbindlist(lapply(cols,function(v)x[!is.na(get(v)),.(n=.N,n_positive=sum(get(v)),fraction=mean(get(v))),by=group][,annotation:=v]));fracdt[,annotation_label:=factor(labs[annotation],levels=labs[cols])]
tests<-rbindlist(lapply(cols,function(v){z<-x[!is.na(get(v))];tab<-table(z$extreme_mode,z[[v]]);ft<-if(all(dim(tab)==c(2,2)))fisher.test(tab)else NULL;data.table(annotation=v,odds_ratio=if(is.null(ft))NA_real_ else unname(ft$estimate),p=if(is.null(ft))NA_real_ else ft$p.value,n=nrow(z))}));tests[,q:=p.adjust(p,'BH')]
fwrite(x,file.path(outdir,'PPC1_uniprot_per_protein.tsv'),sep='\t');fwrite(fracdt,file.path(outdir,'PPC1_uniprot_localization_fractions.tsv'),sep='\t');fwrite(tests,file.path(outdir,'PPC1_uniprot_localization_enrichment.tsv'),sep='\t');fwrite(dt[extreme_mode==TRUE][order(-loading2)],file.path(outdir,'PPC1_high_loading_proteins.tsv'),sep='\t')
p<-ggplot(fracdt,aes(annotation_label,fraction,fill=group))+geom_col(position=position_dodge(.72),width=.65)+scale_y_continuous(labels=percent_format(accuracy=1))+labs(x=NULL,y='Fraction of proteins',fill=NULL)+theme_bw(base_size=12)+theme(panel.grid.minor=element_blank(),axis.text.x=element_text(angle=30,hjust=1),legend.position='top')
save_vector_plot(p,file.path(cfg$ANNEX_PPC_FIGURE_ROOT,'ED_section1_PPC1_localization'),8.5,4.8)
# Relate loading magnitude to protein connectivity if the fresh connectivity
# table has been generated.
cf<-file.path(cfg$ANNEX_PPC_ROOT,'ppc1_biology_inputs','ell2_normalized_unresidualized.tsv');if(file.exists(cf)){cc<-fread(cf);z<-merge(dt[,.(protein,loading2,extreme_mode)],cc,by='protein');fwrite(z,file.path(outdir,'PPC1_loading_connectivity.tsv'),sep='\t');fwrite(data.table(spearman=cor(z$loading2,z$ell2,method='spearman'),pearson=cor(z$loading2,z$ell2)),file.path(outdir,'PPC1_loading_connectivity_summary.tsv'),sep='\t')}
fwrite(data.table(extreme_method=method,n_proteins=nrow(dt),n_extreme=sum(dt$extreme_mode),fraction_loading2_extreme=sum(dt[extreme_mode==TRUE,loading2])/sum(dt$loading2)),file.path(outdir,'PPC1_biology_summary.tsv'),sep='\t');writeLines('complete',file.path(outdir,'COMPLETE'))
