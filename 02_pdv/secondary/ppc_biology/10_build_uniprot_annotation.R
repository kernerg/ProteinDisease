#!/usr/bin/env Rscript
# Build a fresh UniProt localization table for the current 2,923-protein panel.
# This replaces the old annex dependency on a previously generated annotation.
suppressPackageStartupMessages({library(data.table);library(httr);library(jsonlite)})
a<-commandArgs(TRUE);if(length(a)!=1)stop('Usage: Rscript 10_build_uniprot_annotation.R config.R');e<-new.env(parent=baseenv());sys.source(normalizePath(a[1]),envir=e);cfg<-as.list(e);source(file.path(cfg$ANNEX_DIR,'R','annex_helpers.R'));annex_compute_node()
pca<-readRDS(file.path(cfg$INPUT_BUILD_ROOT,'02_natural_ppcs','PCA_normalized_unresidualized.rds'));genes<-rownames(pca$loadings);if(is.null(genes)||anyDuplicated(genes))stop('Invalid protein/gene labels')
outdir<-file.path(cfg$ANNEX_PPC1_BIOLOGY_ROOT,'uniprot');dir.create(outdir,recursive=TRUE,showWarnings=FALSE);cache<-file.path(outdir,'uniprot_localization_per_protein.tsv')
reference<-file.path(cfg$SOURCE_DATA_ROOT,'raw/reference/protein_annotations/uniprot_localization_per_protein.tsv')
annex_need(reference)
x<-fread(reference)
stopifnot(setequal(x$protein,genes),!anyDuplicated(x$protein))
fwrite(x,cache,sep='\t')
writeLines('Frozen supplied annotation release copied; no live API query.',file.path(outdir,'COMPLETE'))
