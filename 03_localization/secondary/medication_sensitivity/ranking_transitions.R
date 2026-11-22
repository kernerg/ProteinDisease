#!/usr/bin/env Rscript
# Compare saved training-fold rankings from the earlier and current designs.
# No protein effect is re-estimated. Keep the design labels explicit: this
# descriptive comparison alone does not isolate a causal medication effect.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(TRUE)
if(length(args)!=3L) stop('Usage: ranking_transitions.R EARLIER_RANKING_ROOT CURRENT_RESULTS OUTPUT_DIRECTORY')
earlier <- normalizePath(args[1]);results <- normalizePath(args[2]);out <- args[3]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
codes <- readLines(file.path(results,'fold_jobs/codes.txt'))
load_rank <- function(directory,fold) {
 z<-fread(file.path(directory,paste0('protein_ranking_fold',fold,'.tsv')))
 stopifnot(nrow(z)==2923L,!anyDuplicated(z$protein),setequal(z$rank,1:2923))
 z[order(rank)]
}
summary <- list();details <- list()
for(code in codes) {
 old <- lapply(1:5,function(f)load_rank(file.path(earlier,code),f))
 new <- lapply(1:5,function(f)load_rank(file.path(results,'03_localization/primary/disease_fits',code),f))
 leaders <- function(z)vapply(z,function(x)x$protein[1],character(1))
 old_top<-leaders(old);new_top<-leaders(new)
 stable_old<-length(unique(old_top))==1L;stable_new<-length(unique(new_top))==1L
 candidates<-sort(unique(c(old_top,new_top)))
 pair<-rbindlist(lapply(candidates,function(protein)rbindlist(lapply(1:5,function(f) {
  # Use a separate key to avoid data.table column/argument name masking.
  old_index<-match(protein,old[[f]]$protein);new_index<-match(protein,new[[f]]$protein)
  data.table(code=code,protein=protein,fold=f,earlier_rank=old[[f]]$rank[old_index],
    current_rank=new[[f]]$rank[new_index])
}))))
 details[[code]]<-pair
 old_leader<-if(stable_old)old_top[1]else NA_character_
 new_leader<-if(stable_new)new_top[1]else NA_character_
 old_new_ranks<-if(stable_old)vapply(new,function(z)z$rank[match(old_leader,z$protein)],integer(1))else rep(NA_integer_,5)
 summary[[code]]<-data.table(code=code,earlier_stable=stable_old,current_stable=stable_new,
  earlier_leading_protein=old_leader,current_leading_protein=new_leader,
  earlier_leader_current_min_rank=min(old_new_ranks),earlier_leader_current_max_rank=max(old_new_ranks),
  earlier_design='Archived non-targeted-medication design',current_design='Current primary covariate design')
}
fwrite(rbindlist(summary),file.path(out,'ranking_transitions.tsv'),sep='\t')
fwrite(rbindlist(details),file.path(out,'leading_protein_fold_rank_changes.tsv'),sep='\t')
writeLines(c('Comparison of the same125 diseases and five frozen folds.',
 'Earlier/current design differences must be retained in interpretation; no causal attribution.'),
 file.path(out,'RANKING_TRANSITION_PROVENANCE.txt'))
