#!/usr/bin/env Rscript
# Regenerate the ORIGINAL PPC figure, with its updated laboratory analysis
# and two public pQTL-summary panels. No PDF clipping or overlays are used.
script <- sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
here <- dirname(normalizePath(script))
args <- commandArgs(TRUE)
if(length(args)!=2L)stop('Supply source_data and figure-output directories.')
input <- file.path(normalizePath(args[1]),'s03')
status <- system2(file.path(R.home('bin'),'Rscript'),
  shQuote(c(file.path(here,'original_PPC_biology.R'),file.path(input,'derived'),args[2],
    file.path(input,'matched'),file.path(here,'original_figure_style.R'))))
if(status!=0L)stop('The original PPC figure renderer failed.')

# The original renderer writes historical aliases as well. Keep only the
# numbered manuscript outputs in the submission figure directory.
unlink(file.path(args[2],c('ED2_PPC_architecture_biology.pdf','ED2_PPC_architecture_biology.png')))
