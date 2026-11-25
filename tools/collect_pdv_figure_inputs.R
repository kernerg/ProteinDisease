#!/usr/bin/env Rscript
# Stage small aggregate inputs for Fig3 and SF2-6. No participant rows leave results.
suppressPackageStartupMessages(library(data.table))
root<-Sys.getenv('PD_RUN_ROOT');source_root<-Sys.getenv('PD_SOURCE_ROOT')
stopifnot(nzchar(root),nzchar(source_root))
out<-file.path(root,'figures/supplementary/figure_data')
put<-function(from,section,name=basename(from)) {
 if(!file.exists(from))stop('Missing upstream aggregate: ',from)
 dest<-file.path(out,section,name);dir.create(dirname(dest),recursive=TRUE,showWarnings=FALSE)
 if(normalizePath(from,mustWork=FALSE)!=normalizePath(dest,mustWork=FALSE))stopifnot(file.copy(from,dest,overwrite=TRUE))
}
# These are supplied published-reference exports, not cohort fit estimates.
stage_hub_references <- function() {
 for(name in c('PPC1_hub_overlap.csv','PPC1_hub_residual_profiles.csv'))
  put(file.path(source_root,'raw/reference/ppc_hubs',name),'s03',file.path('derived',name))
}
if ('--hubs-only' %in% commandArgs(TRUE)) {
 stage_hub_references()
 quit(save='no')
}
# Sum within each shared deletion; keep the original denominator after PPC1 removal.
p<-fread(file.path(root,'02_pdv/primary/proteomic_axes/weighted_replicate_means.tsv'))[grepl('^PPC[0-9]+$',metric)]
p[,last_PPC:=as.integer(sub('PPC','',metric))];setorder(p,replicate,last_PPC)
p[,fraction:=cumsum(fraction)-fraction[1],by=replicate]
p<-p[last_PPC>=2,.(replicate,last_PPC,quantity='Disease-associated component',fraction)]
v<-fread(file.path(root,'02_pdv/primary/proteomic_axes/replicate_variance_fractions.tsv'))[grepl('^PPC[0-9]+$',metric)]
v[,last_PPC:=as.integer(sub('PPC','',metric))];setorder(v,replicate,last_PPC)
v[,fraction:=cumsum(fraction)-fraction[1],by=replicate]
v<-v[last_PPC>=2,.(replicate,last_PPC,quantity='Proteomic variance',fraction)]
z<-rbind(p,v);dir.create(file.path(out,'s02'),recursive=TRUE,showWarnings=FALSE)
fwrite(z,file.path(out,'s02/SuppFig02_PPC_replicates.tsv'),sep='\t')
s<-z[,.(fraction=fraction[replicate==0],SE=sqrt(49/50*sum((fraction[replicate>0]-mean(fraction[replicate>0]))^2))),by=.(last_PPC,quantity)]
fwrite(s,file.path(out,'s02/SuppFig02_PPC_summary.tsv'),sep='\t')
# Physiology/GWAS/annotation collectors already write their derived tables to s03.
lab<-file.path(root,'02_pdv/secondary/laboratory_context/ppc_covariate_architecture')
for(name in c('COMPLETE','PPC1_PPC10_full_model_R2.tsv','PPC1_PPC10_leave_one_block_out_R2.tsv','laboratory_individual_associations.tsv','original_six_block_replay.tsv'))put(file.path(lab,name),'s03',file.path('matched',name))
# Public hub exports are external reference inputs, not individual UKB records.
stage_hub_references()
rob<-file.path(root,'02_pdv/secondary/robustness/figures/tables')
for(name in c('S.tsv','BS.tsv','SEdata.tsv'))put(file.path(rob,name),'s04')
put(file.path(rob,'R.tsv'),'s04','disease_estimates.tsv')
for(name in c('C.tsv','CS.tsv','examples.tsv'))put(file.path(rob,name),'s05')
env<-file.path(root,'02_pdv/secondary/environment_imputed')
for(name in c('weighted_PDV_comparisons.tsv','disease_comparison.tsv','separation_exclusions.tsv'))put(file.path(env,name),'s05')
bio<-file.path(root,'02_pdv/secondary/baseline_biomarker_adjustment')
for(name in c('disease_summary.tsv','paired_comparisons.tsv','biomarker_cohort_summary.tsv'))put(file.path(bio,name),'s05',paste0('biomarker_',name))
sur<-file.path(root,'02_pdv/secondary/survivor_restriction')
for(name in c('disease_comparison_jackknife.tsv','weighted_comparison_jackknife.tsv'))put(file.path(sur,name),'s06')
put(file.path(root,'02_pdv/secondary/random_panel_size/random_panel_point_estimates.tsv'),'s06','random_panel_point_estimates.tsv')
cat('PDV figure-input chain complete; all files come from declared results or source references.\n')
