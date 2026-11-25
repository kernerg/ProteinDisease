#!/usr/bin/env Rscript
# Use the same cohort, disease definitions and liability calibration as primary PDV.
# Only the protein kernel changes: an assay's contribution is weighted by BPR.
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'), 'shared/section_paths.R'))
pd_require_compute()
pd_work_directory('02_pdv/secondary/biological_proportion')
pd_load_primary()
root <- getwd()
a <- inputs()
dir.create(file.path(root, 'fits'), recursive=TRUE, showWarnings=FALSE)
codes <- a$codes
stopifnot(length(codes)==125L, setequal(codes,a$codes))
i <- as.integer(Sys.getenv('SLURM_ARRAY_TASK_ID'))
stopifnot(length(i)==1L,is.finite(i),i>=1L,i<=125L)
cd <- codes[i]
dest <- file.path(root,'fits',paste0(cd,'.tsv'))
if (file.exists(dest)) quit(save='no')
# Build the disease-specific covariates used in the primary fit.
members <- fread(pd_members_file(), data.table=FALSE)
C <- expanded_design(a,members,cd)$C
raw <- a$Y[[cd]]
Y <- cbind(D0_10=raw[,3]-raw[,1],C0=raw[,1])
# Reuse the primary calibration; a different transform would confound the comparison.
ref <- fread(pd_result_file('02_pdv/primary/disease_fits', paste0(cd,'_00.tsv')))
stopifnot(nrow(ref)==1L,ref$code==cd,ref$n_incident==sum(Y[,1]),
          is.finite(ref$full_factor),ref$full_factor>0)
# Match weights by assay, assigning zero to proteins without a BPR estimate.
B <- fread(file.path(root,'weights.tsv'))
stopifnot(!anyDuplicated(B$assay),all(is.finite(B$weight)),all(B$weight>=0&B$weight<=1))
X <- readRDS(a$d$files$canonical_X)
w <- B$weight[match(colnames(X),B$assay)]
n_match <- sum(!is.na(w))
w[is.na(w)] <- 0
stopifnot(ncol(X)==2923L,n_match==2411L,sum(w>0)>0L)
# Multiply each standardized protein by sqrt(weight / sum(weights)).
# This produces the weighted kernel while preserving the original kernel convention.
F <- sweep(X[a$d$canonical_row_index,w>0,drop=FALSE],2,sqrt(w[w>0]/sum(w)),'*')
rm(X);gc()
# Fit the unchanged bivariate estimator using the weighted protein geometry.
g <- geometry(F,C)
f <- fit_one(g,Y,ref$full_factor,g$ne)
stopifnot(is.finite(f$H))
# Save both estimates and the shared incidence weight for collection.
fwrite(data.table(code=cd,n_incident=ref$n_incident,PDV_BPR=f$H,PDV_original=ref$PDV,
                  difference=f$H-ref$PDV,matched_assays=n_match,
                  positive_weights=sum(w>0),full_factor=ref$full_factor),
       paste0(dest,'.tmp'),sep='\t')
stopifnot(file.rename(paste0(dest,'.tmp'),dest))
