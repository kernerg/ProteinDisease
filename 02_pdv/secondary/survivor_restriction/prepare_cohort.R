source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'shared/section_paths.R'))
pd_require_compute()
pd_work_directory('02_pdv/secondary/survivor_restriction')
# Recreate the pre-survival eligibility filters verbatim, without modifying SourceData.
suppressPackageStartupMessages(library(data.table))
P <- pd_code_file('shared/legacy')
S <- pd_source
O <- getwd()
stopifnot(nzchar(Sys.getenv('SLURM_JOB_ID')))
dir.create(O,recursive=TRUE,showWarnings=FALSE)
source(file.path(P,'core/input/helpers.R'))
cfg <- read_input_config(file.path(P,'core/input/input_config.R'))
source(file.path(P,'core/definitions/fixed_effects.R'))
original <- readLines(file.path(P,'core/input/03_prepare_paper_cohort_and_fixed_effects.R'))
start <- grep('^canonical <- fread',original)
end <- grep('^paper0 <- after_geno',original)-1L
s1 <- file.path(cfg$build_root,'01_canonical_proteome')
eval(parse(text=original[start:end]))
# Reuse original 10-year IDs as an exact cohort validation, not just a size check.
a <- readRDS(pd_result_file('shared/intermediates/analysis_bundle.rds'))
A <- after_geno[is.na(days_to_death)|days_to_death>=10*365.25]
B <- after_geno[is.na(days_to_death)|days_to_death>=5*365.25]
stopifnot(setequal(A$eid,a$eid),all(a$eid%in%B$eid))
B <- B[match(canonical_ids[canonical_ids%in%B$eid],eid)]
C <- canonical_fixed_effect_design(B)
stopifnot(setequal(colnames(C),colnames(a$C)))
C <- C[,colnames(a$C),drop=FALSE]
j <- match(a$eid,B$eid)
stopifnot(isTRUE(all.equal(unname(C[j,,drop=FALSE]),unname(a$C),tolerance=1e-10)))
saveRDS(list(cohort=B,C=C,row_index=match(B$eid,canonical_ids),A_rows=j,codes=a$codes,
 canonical_X=a$d$files$canonical_X,denominator=a$d$full_kernel_denominator),file.path(O,'cohort.rds'),compress=FALSE)
fwrite(B[,.(eid)],file.path(O,'ids.tsv'),sep='\t')
fwrite(data.table(cohort=c('10y_survivors','5y_survivors','added_5_to_10y_deaths'),N=c(nrow(A),nrow(B),nrow(B)-nrow(A))),file.path(O,'cohort_summary.tsv'),sep='\t')
# Determine whether the existing disease traits retain the added participants.
q <- readRDS(file.path(S,'intermediate/phenotypes/disease_traits/E11.rds'))
writeLines(c(paste('trait_names',paste(names(q),collapse=',')),paste('trait_N',length(q$eid)),paste('B_missing_in_trait',sum(!B$eid%in%as.character(q$eid)))),file.path(O,'trait_input_schema.txt'))
print(fread(file.path(O,'cohort_summary.tsv')))
