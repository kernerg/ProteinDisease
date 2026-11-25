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
dir.create(DERIVED_DIR,recursive=TRUE,showWarnings=FALSE)
dir.create(NUMBER_DIR,recursive=TRUE,showWarnings=FALSE)
dir.create(TABLE_DIR,recursive=TRUE,showWarnings=FALSE)

status <- data.table(
  input=c('block_unique_R2','full_model_R2','individual_covariates','PPC_SNP_h2'),
  path=c(
    file.path(SECONDARY_PPC_COVARIATE_ROOT,'PPC1_PPC10_leave_one_block_out_R2.tsv'),
    file.path(SECONDARY_PPC_COVARIATE_ROOT,'PPC1_PPC10_full_model_R2.tsv'),
    file.path(SECONDARY_PPC_COVARIATE_ROOT,'PPC1_PPC10_all_covariate_associations.tsv'),
    file.path(SECONDARY_PPC_H2_ROOT,'PPC1_PPC10_snp_h2.tsv')
  )
)
status[,available:=file.exists(path) & file.info(path)$size>0]
fwrite(status,file.path(DERIVED_DIR,'ED1_PPC_axes_status.tsv'),sep='\t')
if (!all(status$available)) {
  message('ED1 PPC-axis collector skipped: missing annex inputs: ', paste(status[available == FALSE, input],collapse=', '))
  quit(save='no',status=0)
}

block <- fread(status[input=='block_unique_R2',path])
full  <- fread(status[input=='full_model_R2',path])
assoc <- fread(status[input=='individual_covariates',path])
h2    <- fread(status[input=='PPC_SNP_h2',path])

require_columns(block,c('PPC','block','incremental_r2','full_r2'),'PPC block decomposition')
require_columns(full,c('PPC','full_r2'),'PPC total measured R2')
require_columns(assoc,c('PPC','variable','block','partial_r2'),'PPC individual associations')
require_columns(h2,c('PPC','h2','h2_se'),'PPC SNP heritability')

ppc_levels <- paste0('PPC',1:10)
block_levels <- c('demographics_lifestyle','sampling_context','blood_cells','serum_biomarkers','prevalent_disease','genetic_ancestry')
block_labels <- c(
  demographics_lifestyle='Demographic / lifestyle',
  sampling_context='Sampling context',
  blood_cells='Blood cells',
  serum_biomarkers='Serum biomarkers',
  prevalent_disease='Prevalent disease',
  genetic_ancestry='Genetic ancestry'
)
pretty_variable <- function(x) {
  z <- gsub('^PREV_','',as.character(x))
  z <- gsub('_',' ',z,fixed=TRUE)
  z <- tools::toTitleCase(tolower(z))
  z <- gsub('Bmi','BMI',z,fixed=TRUE)
  z <- gsub('Ppc','PPC',z,fixed=TRUE)
  z <- gsub('Pc([0-9]+)','PC\\1',z)
  z <- gsub('Hdl','HDL',z,fixed=TRUE)
  z <- gsub('Ldl','LDL',z,fixed=TRUE)
  z
}

block <- block[PPC %in% ppc_levels & block %in% block_levels]
block[,`:=`(
  PPC_number=as.integer(sub('PPC','',PPC)),
  block_label=unname(block_labels[block]),
  unique_r2=pmax(as.numeric(incremental_r2),0)
)]
block[, block_order := match(block, block_levels)]
setorder(block, PPC_number, block_order)
block[, block_order := NULL]

full <- unique(full[PPC %in% ppc_levels,.(PPC,full_r2=as.numeric(full_r2))])
full[,PPC_number:=as.integer(sub('PPC','',PPC))]
setorder(full,PPC_number)

assoc <- assoc[PPC %in% ppc_levels & is.finite(partial_r2)]
assoc[,`:=`(
  PPC_number=as.integer(sub('PPC','',PPC)),
  variable_label=pretty_variable(variable),
  block_label=unname(block_labels[block])
)]
setorder(assoc,PPC_number,-partial_r2)
assoc[,rank_within_PPC:=seq_len(.N),by=PPC]
top_assoc <- assoc[rank_within_PPC<=2]

h2 <- h2[PPC %in% ppc_levels]
h2[,PPC_number:=as.integer(sub('PPC','',PPC))]

# Use the exact natural-PPC variance fractions collected for main Fig. 3c.
# This makes ED1c share the same source of truth as the main-text statement
# about how much proteomic variance each PPC explains.
fig2c_f <- file.path(DERIVED_DIR,'Fig2c_PPC_variance_vs_average_disease_fraction.tsv')
if (!file.exists(fig2c_f)) stop('ED1 requires current Fig. 2 collection: missing ',fig2c_f)
V <- fread(fig2c_f)
require_columns(V,c('PPC_number','natural_proteome_variance_fraction'),'main Fig. 3 PPC variance table')
V <- unique(V[PPC_number %in% 1:10,.(PPC_number,proteome_variance_fraction_main=as.numeric(natural_proteome_variance_fraction))],by='PPC_number')
h2 <- merge(h2,V,by='PPC_number',all.x=TRUE,sort=FALSE)
if ('proteome_variance_fraction' %in% names(h2)) {
  ok <- is.finite(h2$proteome_variance_fraction) & is.finite(h2$proteome_variance_fraction_main)
  if (any(ok) && max(abs(h2$proteome_variance_fraction[ok]-h2$proteome_variance_fraction_main[ok])) > 1e-8)
    warning('PPC h2 table and main Fig. 3 disagree on natural proteome variance fractions; using main Fig. 3 values.')
}
h2[,proteome_variance_fraction:=proteome_variance_fraction_main]
h2[,proteome_variance_fraction_main:=NULL]
h2[,proteome_variance_source:=fig2c_f]
setorder(h2,PPC_number)

# Largest unique block per PPC, useful for both plotting and manuscript numbers.
best_block <- block[order(PPC_number,-unique_r2),.SD[1],by=PPC]

fwrite(block,file.path(DERIVED_DIR,'ED1_PPC_axes_block_unique_R2.tsv'),sep='\t')
fwrite(full,file.path(DERIVED_DIR,'ED1_PPC_axes_total_R2.tsv'),sep='\t')
fwrite(top_assoc,file.path(DERIVED_DIR,'ED1_PPC_axes_top_correlates.tsv'),sep='\t')
fwrite(h2,file.path(DERIVED_DIR,'ED1_PPC_axes_SNP_h2.tsv'),sep='\t')
fwrite(best_block,file.path(TABLE_DIR,'ED_Table_PPC_axes_largest_unique_block.tsv'),sep='\t')

metrics <- list()
add <- function(metric,value,se=NA_real_,p=NA_real_,n=NA_integer_,unit=NA_character_,note=NA_character_) {
  metrics[[length(metrics)+1L]] <<- write_metric_full('ED1_PPC_axes',metric,value,se,p,n,unit,
    source='secondary annex',note=note)
}
if (nrow(full)) {
  imin <- which.min(full$full_r2); imax <- which.max(full$full_r2)
  add('minimum_total_measured_R2',full$full_r2[imin],unit='proportion',note=full$PPC[imin])
  add('maximum_total_measured_R2',full$full_r2[imax],unit='proportion',note=full$PPC[imax])
}
add('n_PPCs_largest_unique_block_serum_biomarkers',sum(best_block$block=='serum_biomarkers'),unit='count')
if (nrow(best_block[PPC=='PPC1'])) add('PPC1_largest_unique_block',best_block[PPC=='PPC1',unique_r2],unit='proportion',note=best_block[PPC=='PPC1',block_label])
for (p in c('PPC1','PPC2','PPC6')) {
  z <- h2[PPC==p]
  if (nrow(z)) {
    add(paste0(p,'_SNP_h2'),z$h2[1],se=z$h2_se[1],unit='proportion')
    add(paste0(p,'_proteome_variance_fraction'),z$proteome_variance_fraction[1],unit='proportion')
  }
}
MET <- if(length(metrics)) rbindlist(metrics,fill=TRUE) else data.table()
fwrite(MET,file.path(NUMBER_DIR,'ED1_PPC_axes_summary_metrics.tsv'),sep='\t')
message('Collected Supplementary PPC-axis architecture tables.')
