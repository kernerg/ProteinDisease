#!/usr/bin/env Rscript
# Reproduce overlap of case sets from the same aligned cumulative diagnoses.
# This collector uses no protein fit or prediction score and exports only
# aggregate case counts for the 7,750 unordered pairs of125 diseases.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(TRUE)
if (length(args) != 2L) stop('Usage: collect.R ANALYSIS_BUNDLE OUTPUT_DIRECTORY')
bundle <- readRDS(args[1])
output <- args[2]
dir.create(output, recursive=TRUE, showWarnings=FALSE)
codes <- sort(bundle$codes)
stopifnot(length(codes)==125L, !anyDuplicated(bundle$eid))
rows <- list()
for (definition in c('incident_0to10','prevalent_plus_incident_by10')) {
  # Each participant contributes at most once to each disease case set.
  cases <- vapply(codes, function(code) {
    raw <- bundle$Y[[code]]
    stopifnot(nrow(raw)==length(bundle$eid),ncol(raw)==3L,all(raw %in% 0:1),
              all(raw[,1]<=raw[,2]),all(raw[,2]<=raw[,3]))
    if(definition=='incident_0to10') raw[,3]-raw[,1] else raw[,3]
  }, numeric(length(bundle$eid)))
  intersection <- crossprod(cases)
  counts <- colSums(cases)
  pairs <- which(upper.tri(intersection),arr.ind=TRUE)
  union <- counts[pairs[,1]]+counts[pairs[,2]]-intersection[pairs]
  stopifnot(all(union>0),nrow(pairs)==7750L)
  rows[[definition]] <- data.table(definition=definition,A=codes[pairs[,1]],B=codes[pairs[,2]],
    n_A=counts[pairs[,1]],n_B=counts[pairs[,2]],intersection=intersection[pairs],
    union=union,jaccard=intersection[pairs]/union)
}
pairs <- rbindlist(rows)
summary <- pairs[,.(participants=length(bundle$eid),diseases=125L,pairs=.N,
  median=median(jaccard),maximum=max(jaccard),pairs_ge_50pct=sum(jaccard>=.5),
  pairs_gt_50pct=sum(jaccard>.5)),by=definition]
fwrite(pairs,file.path(output,'all_pair_jaccard.tsv'),sep='\t')
fwrite(summary,file.path(output,'summary.tsv'),sep='\t')
writeLines(c(paste('Input MD5:',unname(tools::md5sum(args[1]))),
 'Jaccard=intersection/union; unweighted summary across all7750 unordered pairs.',
 'Incident statuses use the frozen cohort and cumulative C0/C5/C10 diagnoses.'),
 file.path(output,'PROVENANCE.txt'))
print(summary)
