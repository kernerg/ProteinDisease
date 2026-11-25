#!/usr/bin/env Rscript
# Export both localization designs in the same human-readable, P50-sorted form.
# Rounding here affects presentation only; the source estimates remain unchanged.
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'shared/section_paths.R'))
suppressPackageStartupMessages(library(data.table))
labels <- fread(pd_code_file('tables/disease_labels.tsv'))
annotation <- fread(pd_code_file('tables/main/leading_protein_annotations.csv'))
protein_names <- unique(annotation[,.(leading_protein,protein_name)])
protein_names <- protein_names[!duplicated(leading_protein)]
output <- pd_result_file('03_localization/secondary/medication_sensitivity')
dir.create(output,recursive=TRUE,showWarnings=FALSE)
roots <- c(earlier=pd_result_file('04_prediction/secondary/no_targeted_medication/rebuilt'),
           medication_adjusted=Sys.getenv('PD_RUN_ROOT'))
for (name in names(roots)) {
  root <- roots[[name]]
  summary <- fread(file.path(root,'03_localization/primary/summary/disease_summary.tsv'))
  stopifnot(nrow(summary)==125L)
  leaders <- rbindlist(lapply(summary$code,function(code) {
    ranking <- lapply(1:5,function(f)fread(file.path(root,'03_localization/primary/disease_fits',code,
                                                  paste0('protein_ranking_fold',f,'.tsv')))[order(rank)])
    first <- vapply(ranking,function(x)x$protein[1],character(1))
    stable <- uniqueN(first)==1L
    sign <- vapply(ranking,function(x)sign(x$beta_D0_10[1]),numeric(1))
    data.table(code=code,stable=stable,leading_protein=if(stable)first[1]else NA_character_,
               direction=if(stable && uniqueN(sign)==1L)if(sign[1]>0)'+'else '-'else NA_character_)
  }))
  x <- merge(merge(summary,leaders,by='code'),labels,by='code')
  x <- merge(x,protein_names,by='leading_protein',all.x=TRUE)
  setorder(x,P50,code)
  table <- data.table(seq_len(nrow(x)),x$code,x$disease,x$n_incident,
    round(x$P50,2),round(x$P50_SE,2),ifelse(x$stable,'Yes','No'),
    x$leading_protein,x$protein_name,x$direction)
  setnames(table,c('P50 rank','ICD-10','Disease','0–10-year incident cases','P50 (proteins)',
    'P50 bootstrap SE (proteins)','Same top protein in all five folds','Consistent top protein',
    'Protein name','BLUP direction'))
  fwrite(table,file.path(output,paste0(name,'.csv')),na='')
}
