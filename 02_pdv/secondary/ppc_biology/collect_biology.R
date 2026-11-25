#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'02_pdv/secondary/ppc_biology/config.R'))
cfg<-as.list(environment())
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'figures/R/manuscript_helpers.R'))
DERIVED_DIR<-file.path(Sys.getenv('PD_RUN_ROOT'),'figures/supplementary/figure_data/s03/derived')
TABLE_DIR<-file.path(Sys.getenv('PD_RUN_ROOT'),'02_pdv/secondary/ppc_biology/tables')
NUMBER_DIR<-TABLE_DIR
SECONDARY_PPC_COVARIATE_ROOT<-file.path(ANNEX_PPC_ROOT,'ppc_covariate_architecture')
SECONDARY_PPC_H2_ROOT<-ANNEX_PPC_H2_ROOT
SECONDARY_PPC1_BIOLOGY_ROOT<-file.path(ANNEX_PPC1_BIOLOGY_ROOT,'analysis')
SECONDARY_PPC_GWAS_ROOT<-file.path(ANNEX_PPC_GWAS_ROOT,'no_covariates')
dir.create(DERIVED_DIR,recursive=TRUE,showWarnings=FALSE);dir.create(NUMBER_DIR,recursive=TRUE,showWarnings=FALSE);dir.create(TABLE_DIR,recursive=TRUE,showWarnings=FALSE)
paths <- list(
  loadings=file.path(SECONDARY_PPC1_BIOLOGY_ROOT,'PPC1_loading_extreme_assignment.tsv'),
  biology_summary=file.path(SECONDARY_PPC1_BIOLOGY_ROOT,'PPC1_biology_summary.tsv'),
  localization_fraction=file.path(SECONDARY_PPC1_BIOLOGY_ROOT,'PPC1_uniprot_localization_fractions.tsv'),
  localization_test=file.path(SECONDARY_PPC1_BIOLOGY_ROOT,'PPC1_uniprot_localization_enrichment.tsv'),
  gwas=file.path(SECONDARY_PPC_GWAS_ROOT,'PPC1.all_chr.glm.linear.tsv.gz'),
  lead=file.path(SECONDARY_PPC_GWAS_ROOT,'PPC1_PPC10.lead_loci.annotation_summary.tsv')
)
status <- data.table(input=names(paths),path=unlist(paths,use.names=FALSE))
status[,available:=file.exists(path)&file.info(path)$size>0]
fwrite(status,file.path(DERIVED_DIR,'ED2_PPC1_biology_status.tsv'),sep='\t')
if (!all(status$available)) {message('ED2 PPC1-biology collector skipped: missing annex inputs: ',paste(status[available == FALSE, input],collapse=', '));quit(save='no',status=0)}

L<-fread(paths$loadings); BS<-fread(paths$biology_summary); F<-fread(paths$localization_fraction); T<-fread(paths$localization_test)
G<-fread(paths$gwas); A<-fread(paths$lead)
require_columns(L,c('protein','loading','loading2','extreme_mode'),'PPC1 loading assignment')
require_columns(F,c('group','fraction','annotation','annotation_label'),'PPC1 localization fractions')
require_columns(T,c('annotation','p','q'),'PPC1 localization tests')
require_columns(G,c('#CHROM','POS','P','TEST'),'PPC1 GWAS')
require_columns(A,c('PPC','rsid','CHR','POS','P','pQTL_genes'),'PPC lead-locus annotation')
for(v in c('nearest_gene','best_L2G_gene','locus')) if(!v%in%names(A)) A[,(v):=NA_character_]

# Rank-ordered PPC1 loadings.
setorder(L,-loading2); L[,loading_rank:=seq_len(.N)]
fwrite(L,file.path(DERIVED_DIR,'ED2_PPC1_loading_rank.tsv'),sep='\t')

# Localization fractions + inferential columns.
LF <- merge(F,T[,.(annotation,odds_ratio,p,q)],by='annotation',all.x=TRUE)
LF[,group:=factor(group,levels=c('Background','PPC1 high-loading'))]
fwrite(LF,file.path(DERIVED_DIR,'ED2_PPC1_localization.tsv'),sep='\t')
fwrite(T,file.path(TABLE_DIR,'ED_Table_PPC1_uniprot_localization_enrichment.tsv'),sep='\t')

# Deterministic manuscript-size PPC1 Manhattan subset: all P<1e-5 + every 80th background marker.
GW <- G[TEST=='ADD' & is.finite(P) & is.finite(POS)]
setnames(GW,'#CHROM','CHR')
GW[,CHR:=as.integer(CHR)]; setorder(GW,CHR,POS); GW[,row_id:=seq_len(.N)]
GWplot <- GW[P<1e-5 | row_id%%80L==0L]
chrmax <- GW[,.(chr_max=max(as.numeric(POS),na.rm=TRUE)),by=CHR][order(CHR)]
chrmax[, chr_max := as.numeric(chr_max)]
chrmax[, offset := shift(cumsum(chr_max), fill=0)]
GWplot <- merge(GWplot, chrmax[,.(CHR,offset)], by='CHR', all.x=TRUE, sort=FALSE)
GWplot[, x := as.numeric(POS) + as.numeric(offset)]
ticks <- chrmax[,.(CHR, x=as.numeric(offset) + chr_max/2)]
fwrite(GWplot,file.path(DERIVED_DIR,'ED2_PPC1_GWAS_manhattan.tsv.gz'),sep='\t')
fwrite(ticks,file.path(DERIVED_DIR,'ED2_PPC1_GWAS_chr_ticks.tsv'),sep='\t')

# Lead loci and molecular-QTL breadth.
Lead <- A[PPC=='PPC1']
count_semicolon <- function(x) {
  vapply(as.character(x),function(s){if(is.na(s)||!nzchar(s)) return(0L); length(unique(Filter(nzchar,strsplit(s,';',fixed=TRUE)[[1]])))},integer(1))
}
Lead[,n_pQTL_genes:=count_semicolon(pQTL_genes)]
Lead[,is_GP6:=rsid=='rs892090' | nearest_gene=='GP6' | best_L2G_gene=='GP6' | grepl('(^|;)GP6($|;)',pQTL_genes)]
Lead[,locus_fallback:=ifelse(!is.na(locus)&nzchar(locus),locus,paste0('chr',CHR,':',POS))]
Lead[,locus_label:=fifelse(!is.na(rsid)&nzchar(rsid),rsid,fifelse(!is.na(nearest_gene)&nzchar(nearest_gene),nearest_gene,locus_fallback))]
setorder(Lead,-n_pQTL_genes,P)
fwrite(Lead,file.path(DERIVED_DIR,'ED2_PPC1_lead_loci_pQTL.tsv'),sep='\t')

metrics<-list(); add<-function(metric,value,se=NA_real_,p=NA_real_,n=NA_integer_,unit=NA_character_,note=NA_character_) metrics[[length(metrics)+1L]]<<-write_metric_full('ED2_PPC1_biology',metric,value,se,p,n,unit,'secondary annex',note)
if(nrow(BS)){if('n_extreme'%in%names(BS))add('n_high_loading_proteins',BS$n_extreme[1],unit='count');if('fraction_loading2_extreme'%in%names(BS))add('fraction_PPC1_loading2_high_set',BS$fraction_loading2_extreme[1],unit='proportion')}
for (ann in unique(LF$annotation)) {
  z<-LF[annotation==ann]
  for(g in c('PPC1 high-loading','Background')) if(nrow(z[as.character(group)==g])) add(paste0('localization_',ann,'_',gsub('[^A-Za-z0-9]+','_',g)),z[as.character(group)==g,fraction][1],unit='proportion')
  tt<-T[annotation==ann]; if(nrow(tt)) add(paste0('localization_',ann,'_Fisher'),tt$odds_ratio[1],p=tt$p[1],unit='odds_ratio',note=paste0('BH q=',format(tt$q[1],digits=4)))
}
gp<-Lead[is_GP6==TRUE][order(P)]
if(nrow(gp)){add('GP6_rs892090_P',gp$P[1],unit='p_value',note=gp$rsid[1]);add('GP6_locus_n_pQTL_genes',gp$n_pQTL_genes[1],unit='count',note=gp$pQTL_genes[1])}
MET<-if(length(metrics))rbindlist(metrics,fill=TRUE)else data.table();fwrite(MET,file.path(NUMBER_DIR,'ED2_PPC1_biology_summary_metrics.tsv'),sep='\t')
message('Collected Supplementary PPC1 biology/GWAS tables.')
