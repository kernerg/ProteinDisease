#!/usr/bin/env Rscript
# Check the input chain for every primary disease without refitting models.
# The report distinguishes file existence/alignment from a numerical fit replay.
suppressPackageStartupMessages(library(data.table))
args<-commandArgs(TRUE)
if(length(args)!=3L)stop('Usage: verify_source_inputs.R SOURCE_ROOT RESULTS_ROOT CODE_ROOT')
source_root<-normalizePath(args[1]);results<-normalizePath(args[2]);package<-normalizePath(args[3])
out<-file.path(results,'provenance/source_chain');dir.create(out,recursive=TRUE,showWarnings=FALSE)
bundle_file<-file.path(source_root,'intermediate/medications/all_disease/inputs.rds')
original<-readRDS(bundle_file)
a<-readRDS(file.path(results,'shared/intermediates/analysis_bundle.rds'))
stopifnot(identical(original$eid,a$eid),identical(original$fold,a$fold),identical(original$Y,a$Y))
source(file.path(package,'shared/legacy/workflow/secondary/medication_adjustment/common.R'))
source(file.path(package,'shared/design.R'))
members_file<-file.path(results,'selected_pooled_class_members.tsv')
if(!file.exists(members_file))stop('Missing selected medication membership: ',members_file)
m<-fread(members_file,data.table=FALSE)
stopifnot(length(a$codes)==125L,!anyDuplicated(a$eid),setequal(a$fold,1:5),setequal(a$group,1:50))
rows<-lapply(a$codes,function(code) {
 input_file<-file.path(results,'04_prediction/primary/crossfit/model_inputs',code,'baseline_incident_C0_C10.rds')
 d<-readRDS(input_file);expected<-expanded_design(a,m,code)$C
 point<-fread(file.path(results,'02_pdv/primary/disease_fits',paste0(code,'_00.tsv')))
 temporal<-fread(file.path(results,'06_temporal/primary/interval_components',paste0(code,'_00.tsv')))
 source_match<-identical(as.character(d$eid),as.character(a$eid))&&identical(as.integer(d$fold),as.integer(a$fold))&&
  isTRUE(all.equal(unname(d$Y_cumulative),unname(a$Y[[code]][,c(1,3),drop=FALSE]),check.attributes=FALSE))
 design_match<-isTRUE(all.equal(unname(d$C),unname(expected),tolerance=1e-10,check.attributes=FALSE))
 incident<-sum(a$Y[[code]][,3]-a$Y[[code]][,1])
 data.table(code=code,source_alignment=source_match,covariate_design_match=design_match,
  protein_source_exists=file.exists(d$canonical_X),protein_source_under_SourceData=startsWith(d$canonical_X,paste0(source_root,'/')),
  source_incident=incident,primary_case_count_match=point$n_incident==incident,
  temporal_case_count_match=temporal$n_incident==incident,input_md5=unname(tools::md5sum(input_file)))
})
checks<-rbindlist(rows)
fwrite(checks,file.path(out,'all_disease_input_checks.tsv'),sep='\t')
# Inspect declared input references, including unexpected external dependencies.
files<-unlist(a$d$files)
refs<-data.table(field=names(files),path=as.character(files))
refs[,`:=`(exists=file.exists(path),under_SourceData=startsWith(path,paste0(source_root,'/')))]
fwrite(refs,file.path(out,'declared_source_files.tsv'),sep='\t')
fwrite(data.table(input=c('Analysis bundle','Selected medication members'),path=c(bundle_file,members_file),
 md5=unname(tools::md5sum(c(bundle_file,members_file)))),file.path(out,'source_receipts.tsv'),sep='\t')
writeLines(c('All125 disease input records checked against the declared SourceData bundle.',
 'Input identity/design agreement is distinct from refitting/validating the estimator.',
 'Review any external source reference and any failed input flag before certification.'),file.path(out,'README.txt'))
print(checks[,lapply(.SD,function(x)sum(!x)),.SDcols=c('source_alignment','covariate_design_match','protein_source_exists','protein_source_under_SourceData','primary_case_count_match','temporal_case_count_match')])

required_flags<-c('source_alignment','covariate_design_match','protein_source_exists','protein_source_under_SourceData','primary_case_count_match','temporal_case_count_match')
stopifnot(all(vapply(checks[,..required_flags],function(x)all(!is.na(x)&x),logical(1))))
cat('PASS: all125 disease input, design and source-location checks.\n')
