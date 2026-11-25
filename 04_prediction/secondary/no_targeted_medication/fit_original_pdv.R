#!/usr/bin/env Rscript
# Supply the genuine PDV denominator required by the shared prediction worker.
# This branch uses the original non-medication covariates, without age squared.
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'shared/section_paths.R'))
pd_require_compute()
pd_load_primary()
pd_work_directory('')
a <- inputs()
code <- commandArgs(TRUE)[1]
stopifnot(code %in% a$codes)
output <- pd_result_file('02_pdv/primary/disease_fits',paste0(code,'_00.tsv'))
if (file.exists(output)) quit(save='no')
C <- a$C
raw <- a$Y[[code]]
Y <- cbind(D0_10=raw[,3]-raw[,1],C0=raw[,1])
scale <- calibrate(a,0L,code,rep(TRUE,length(a$eid)))$factor
X <- readRDS(a$d$files$canonical_X)
F <- X[a$d$canonical_row_index,,drop=FALSE]/sqrt(a$d$full_kernel_denominator)
rm(X);gc()
g <- geometry(F,C)
fit <- fit_one(g,Y,scale,g$ne)
dir.create(dirname(output),recursive=TRUE,showWarnings=FALSE)
fwrite(data.table(code=code,replicate=0L,n_incident=sum(Y[,1]),PDV=fit$H,
                  full_factor=scale),output,sep='\t')
