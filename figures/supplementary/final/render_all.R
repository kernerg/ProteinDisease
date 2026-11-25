#!/usr/bin/env Rscript
# Rebuild every supplementary figure from the accompanying saved aggregates.
# No participant-level data or O2 access is needed for this plotting step.
script <- sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
here <- dirname(normalizePath(script))
args <- commandArgs(TRUE)
if(length(args)!=2L)stop('Usage: Rscript scripts/render_all.R source_data figures')
inputs <- normalizePath(args[1]);dir.create(args[2],recursive=TRUE,showWarnings=FALSE)
outputs <- normalizePath(args[2])
renderers <- sort(list.files(here,pattern='^[0-9]{2}_.*[.]R$',full.names=TRUE))
stopifnot(length(renderers)==14L)
for(file in renderers){
 message('Rendering ',basename(file))
 status <- system2(file.path(R.home('bin'),'Rscript'),shQuote(c(file,inputs,outputs)))
 if(status!=0L)stop('Stopped at ',basename(file),'; inspect that input rather than rerunning model fits.')
}
