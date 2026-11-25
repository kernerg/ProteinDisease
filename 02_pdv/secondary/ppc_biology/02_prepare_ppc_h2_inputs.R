#!/usr/bin/env Rscript
# Prepare the exact phenotype/covariate design used by the historical PPC SNP-h2
# analysis, but from the current natural PPC scores.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=1L) stop('Usage: Rscript 02_prepare_ppc_h2_inputs.R config.R')
e <- new.env(parent=baseenv()); sys.source(normalizePath(args[1]),envir=e); cfg <- as.list(e)
source(file.path(cfg$ANNEX_DIR,'R','annex_helpers.R')); annex_compute_node()

scores_file <- file.path(cfg$INPUT_BUILD_ROOT,'02_natural_ppcs','PPC1_to_PPC20_scores.tsv.gz')
for (f in c(scores_file,cfg$ANNEX_EXTENDED_COVARIATES,paste0(cfg$ANNEX_SNP_GRM,'.grm.id'))) annex_need(f)
out <- file.path(cfg$ANNEX_PPC_H2_ROOT,'inputs'); if (dir.exists(out)) annex_stop('Refusing to overwrite: ',out); dir.create(out,recursive=TRUE)

p <- fread(scores_file); if (!'IID'%in%names(p)) { if ('eid'%in%names(p)) p[,IID:=as.character(eid)] else stop('No participant ID in PPC scores') }
p[,IID:=as.character(IID)]; ppc <- paste0('PPC',1:10); if(!all(ppc%in%names(p)))stop('Missing PPC1-PPC10 scores')
ids <- fread(paste0(cfg$ANNEX_SNP_GRM,'.grm.id'),header=FALSE,colClasses='character'); setnames(ids,1:2,c('FID','IID')); ids[,IID:=as.character(IID)]
j <- match(ids$IID,p$IID); if(anyNA(j))stop('SNP-GRM IDs missing from current PPC scores'); p <- p[j]

c <- fread(cfg$ANNEX_EXTENDED_COVARIATES); if(!'eid'%in%names(c))setnames(c,1,'eid'); c[,eid:=as.character(eid)]; c<-unique(c,by='eid'); j<-match(ids$IID,c$eid); if(anyNA(j))stop('SNP-GRM IDs missing from extended covariates'); c<-c[j]
need <- c('BMI','AGE','BASELINE_PROTEIN_DATE',paste0('GENETIC_PC',1:20),paste0('BLOOD_PC',1:5),'SEX','SMOKING_STATUS','ALCOHOL_DRINKER_STATUS')
miss<-setdiff(need,names(c)); if(length(miss))stop('Missing historical PPC-h2 covariates: ',paste(miss,collapse=', '))
c[,AGE2:=as.numeric(AGE)^2]; c[,BASELINE_PROTEIN_DATE_NUM:=as.numeric(as.IDate(BASELINE_PROTEIN_DATE))]
qnames <- c(
  'BMI','AGE','AGE2','BASELINE_PROTEIN_DATE_NUM',
  paste0('GENETIC_PC',1:20),
  paste0('BLOOD_PC',1:5)
)

for (v in qnames) {
  c[, (v) := suppressWarnings(as.numeric(get(v)))]
}

catnames <- c(
  'SEX',
  'SMOKING_STATUS',
  'ALCOHOL_DRINKER_STATUS'
)

catdt <- c[
  ,
  lapply(.SD, function(x) as.integer(as.factor(x))),
  .SDcols = catnames
]

# ------------------------------------------------------------
# Restrict PPC-h2 analysis to complete phenotype/covariate data.
# The SNP GRM may contain a larger participant set; GCTA will
# intersect the phenotype/covariate IDs with the GRM.
# ------------------------------------------------------------

qmat <- as.matrix(c[, ..qnames])
cmat <- as.matrix(catdt)
pmat <- as.matrix(p[, ..ppc])

# Report the source of missingness before filtering.
q_missing <- colSums(!is.finite(qmat))
c_missing <- colSums(!is.finite(cmat))
p_missing <- colSums(!is.finite(pmat))

message("Non-finite quantitative covariates:")
print(q_missing[q_missing > 0])

message("Non-finite categorical covariates:")
print(c_missing[c_missing > 0])

message("Non-finite PPC phenotypes:")
print(p_missing[p_missing > 0])

keep <- (
  rowSums(!is.finite(qmat)) == 0L &
  rowSums(!is.finite(cmat)) == 0L &
  rowSums(!is.finite(pmat)) == 0L
)

message(
  "PPC-h2 complete-case restriction: ",
  sum(keep), " / ", length(keep),
  " participants retained; ",
  sum(!keep), " excluded."
)

if (sum(keep) < 1000L) {
  stop("Unexpectedly small complete-case PPC-h2 sample.")
}

# Record exclusions before subsetting.
excluded <- data.table(
  FID = ids$FID[!keep],
  IID = ids$IID[!keep],
  n_nonfinite_quantitative =
    rowSums(!is.finite(qmat))[!keep],
  n_nonfinite_categorical =
    rowSums(!is.finite(cmat))[!keep],
  n_nonfinite_ppc =
    rowSums(!is.finite(pmat))[!keep]
)

ids   <- ids[keep]
p     <- p[keep]
c     <- c[keep]
catdt <- catdt[keep]

ph <- data.table(
  FID = ids$FID,
  IID = ids$IID
)

for (v in ppc) {
  ph[[v]] <- as.numeric(p[[v]])
}

qc <- cbind(
  data.table(FID=ids$FID, IID=ids$IID),
  c[, ..qnames]
)

cc <- cbind(
  data.table(FID=ids$FID, IID=ids$IID),
  catdt
)

fwrite(
  excluded,
  file.path(out, 'excluded_nonfinite_covariates.tsv'),
  sep='\t'
)

fwrite(
  data.table(
    variable = c(qnames, catnames, ppc),
    type = c(
      rep('quantitative_covariate', length(qnames)),
      rep('categorical_covariate', length(catnames)),
      rep('phenotype', length(ppc))
    ),
    n_nonfinite = c(
      q_missing,
      c_missing,
      p_missing
    )
  ),
  file.path(out, 'missingness_summary.tsv'),
  sep='\t'
)
fwrite(ph,file.path(out,'PPC1_PPC10.pheno.tsv'),sep='\t')
fwrite(qc,file.path(out,'PPC1_PPC10.qcovar.tsv'),sep='\t')
fwrite(cc,file.path(out,'PPC1_PPC10.covar.tsv'),sep='\t')
fwrite(data.table(type=c(rep('quantitative',length(qnames)),rep('categorical',length(catnames))),covariate=c(qnames,catnames)),file.path(out,'covariate_manifest.tsv'),sep='\t')
fwrite(data.table(file=c(scores_file,cfg$ANNEX_EXTENDED_COVARIATES,paste0(cfg$ANNEX_SNP_GRM,'.grm.id')),md5=unname(tools::md5sum(c(scores_file,cfg$ANNEX_EXTENDED_COVARIATES,paste0(cfg$ANNEX_SNP_GRM,'.grm.id'))))),file.path(out,'input_hashes.tsv'),sep='\t')
writeLines('complete',file.path(out,'COMPLETE'))
message('Prepared PPC SNP-h2 inputs for N=',nrow(ph),' participants.')
