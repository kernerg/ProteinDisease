#!/usr/bin/env Rscript
# Initialize an analysis from the study's prepared, authorized SourceData.
# This route reuses preprocessing, cohort selection and frozen folds already
# supplied in SourceData. It does not claim to repeat raw-field extraction.
suppressPackageStartupMessages(library(data.table))
args<-commandArgs(TRUE)
if(length(args)!=4L)stop('Usage: import_prepared_inputs.R SOURCE_ROOT PREPARED_BUNDLE MEDICATION_MEMBERS RESULTS_ROOT')
source_root<-normalizePath(args[1]);input<-normalizePath(args[2]);members<-normalizePath(args[3])
results<-args[4];dir.create(results,recursive=TRUE,showWarnings=FALSE);results<-normalizePath(results)
stopifnot(startsWith(input,paste0(source_root,'/')),startsWith(members,paste0(source_root,'/')),
 !startsWith(results,paste0(source_root,'/')), !startsWith(source_root,paste0(results,'/')))
a<-readRDS(input);stopifnot(length(a$codes)==125L,!anyDuplicated(a$eid),setequal(a$fold,1:5),setequal(a$group,1:50))
# Paths inside a serialized bundle may refer to the original storage root.
# Resolve declared raw/intermediate files under the analyst's SourceData root.
changes<-list()
for(name in names(a$d$files)) {
 old<-a$d$files[[name]]
 if(!is.character(old)||length(old)!=1L)next
 if(startsWith(old,paste0(source_root,'/'))&&file.exists(old))next
 match<-regexpr('/(raw|intermediate)/',old,perl=TRUE)
 if(match>0) {
  relative<-substring(old,match+1L);candidate<-file.path(source_root,relative)
  if(file.exists(candidate)) {
   a$d$files[[name]]<-candidate
   changes[[name]]<-data.table(field=name,old_path=old,new_path=candidate)
  }
 }
}
stopifnot(file.exists(a$d$files$canonical_X))
out<-file.path(results,'shared/intermediates');dir.create(out,recursive=TRUE,showWarnings=FALSE)
destination<-file.path(out,'analysis_bundle.rds')
if(file.exists(destination)) {
 existing<-readRDS(destination)
 stopifnot(isTRUE(all.equal(existing,a,check.attributes=FALSE)))
} else saveRDS(a,destination,compress=FALSE)
selected<-file.path(results,'selected_pooled_class_members.tsv')
if(file.exists(selected))stopifnot(identical(readBin(selected,'raw',n=file.info(selected)$size),
                                          readBin(members,'raw',n=file.info(members)$size))) else
 stopifnot(file.copy(members,selected))
receipt<-data.table(input=c('Prepared analysis bundle','Selected medication membership'),
 source=c(input,members),md5=unname(tools::md5sum(c(input,members))))
fwrite(receipt,file.path(out,'prepared_input_receipts.tsv'),sep='\t')
if(length(changes))fwrite(rbindlist(changes),file.path(out,'source_path_relocations.tsv'),sep='\t')
cat('Prepared SourceData imported; frozen cohort, outcomes and resampling retained.\n')
