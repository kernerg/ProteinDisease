#!/usr/bin/env Rscript
# The published coverage panel uses full-cohort point estimates only. Keep
# failed fits in the numerical file; the figure applies one common valid set
# across all panel sizes, so disease selection cannot differ between sizes.
suppressPackageStartupMessages(library(data.table))
root<-file.path(Sys.getenv('PD_RUN_ROOT'),'02_pdv/secondary/random_panel_size')
manifest<-fread(file.path(root,'panel_manifest.tsv'))
codes<-readLines(file.path(Sys.getenv('PD_RUN_ROOT'),'fold_jobs/codes.txt'))
files<-unlist(lapply(manifest$panel_id,function(id)file.path(root,'delete_00',paste0(id,'_',codes,'.tsv'))))
if(!all(file.exists(files)))stop('Missing panel fits; complete all 15 panels and 125 diseases before collection.')
x<-rbindlist(lapply(files,fread),fill=TRUE)
stopifnot(!anyDuplicated(x[,.(panel_id,code,liability_model)]),all(x$replicate==0L))
fwrite(x,file.path(root,'random_panel_point_estimates.tsv'),sep='\t')
fwrite(x[!(fit_ok%in%TRUE)|!is.finite(estimate)],file.path(root,'point_failures.tsv'),sep='\t')
cat('Saved all point estimates, retaining failed-fit flags.\n')
