#!/usr/bin/env Rscript
# Synthetic check for two real input risks: extra source participants and
# independently shuffled exports. No UK Biobank participant data are used.
arguments <- commandArgs(TRUE)
code_root <- if(length(arguments))normalizePath(arguments[1])else normalizePath('.')
builder <- file.path(code_root,'tools/build_analysis_bundle.R')
root <- tempfile('bundle-alignment-');dir.create(root)
set.seed(20261118)
source_ids <- sprintf('synthetic_%03d',1:60)
proteins <- matrix(rnorm(60*2923),nrow=60,dimnames=list(source_ids,paste0('protein_',1:2923)))
saveRDS(proteins,file.path(root,'proteins.rds'))
selected <- source_ids[11:60]
allocation <- data.frame(eid=sample(selected),fold=rep(1:5,10),group=1:50)
covariates <- data.frame(eid=sample(source_ids))
covariates$AGE <- match(covariates$eid,source_ids)
covariates$BMI <- 20+match(covariates$eid,source_ids)/4
medications <- data.frame(eid=sample(source_ids))
medications$example <- as.integer(match(medications$eid,source_ids)%%3==0)
codes <- c(sprintf('A%02d',0:99),sprintf('B%02d',0:24))
phenotypes <- expand.grid(eid=source_ids,code=codes,stringsAsFactors=FALSE)
index <- match(phenotypes$eid,source_ids)
phenotypes$C0 <- as.integer(index%%7==0)
phenotypes$C5 <- pmax(phenotypes$C0,as.integer(index%%5==0))
phenotypes$C10 <- pmax(phenotypes$C5,as.integer(index%%3==0))
phenotypes <- phenotypes[sample(nrow(phenotypes)),]
write <- function(x,name)write.table(x,file.path(root,name),sep='\t',quote=FALSE,row.names=FALSE)
write(allocation,'resamples.tsv');write(covariates,'covariates.tsv');write(medications,'medications.tsv');write(phenotypes,'phenotypes.tsv')
input <- file.path(root,c('proteins.rds','covariates.tsv','medications.tsv','phenotypes.tsv','resamples.tsv'))
output <- file.path(root,'bundle.rds')
run <- function(destination)system2(file.path(R.home('bin'),'Rscript'),c(shQuote(builder),shQuote(c(input,destination))),stdout=FALSE,stderr=FALSE)
stopifnot(run(output)==0L)
a <- readRDS(output)
stopifnot(identical(a$eid,selected),identical(a$d$canonical_row_index,11:60),a$d$full_kernel_denominator==2923L,
 all(a$C[,'AGE']==11:60),all(a$M[,'example']==as.integer((11:60)%%3==0)),
 identical(a$fold,as.integer(allocation$fold[match(selected,allocation$eid)])),
 all(a$Y[['A00']][,'C10']==as.integer((11:60)%%7==0|(11:60)%%5==0|(11:60)%%3==0)))
# Reject an incomplete export rather than silently dropping a participant.
write(covariates[covariates$eid!=selected[1],],'covariates.tsv')
bad_output <- file.path(root,'must_not_exist.rds')
stopifnot(run(bad_output)!=0L,!file.exists(bad_output))
# Re-running cannot silently overwrite an already generated bundle.
write(covariates,'covariates.tsv');stopifnot(run(output)!=0L)
unlink(root,recursive=TRUE)
cat('PASS: superset proteins, shuffled exports, exact row alignment, missing-ID rejection, overwrite protection\n')
