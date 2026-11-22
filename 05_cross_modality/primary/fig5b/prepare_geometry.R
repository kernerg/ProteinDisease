#!/usr/bin/env Rscript
# Rebuild the matched-cohort geometry from the actual prepared SourceData.
# This adapter preserves production feature axes and deletion assignments.
# Numerical replay against the saved production geometry remains required
# before certifying this newly mapped preparation route.
suppressPackageStartupMessages(library(data.table))
package <- Sys.getenv('PD_EXPANDED_CODE_ROOT')
source(file.path(package,'shared/legacy_helpers/grm_helpers.R'))
args <- commandArgs(TRUE)
if(length(args)!=1L || !as.integer(args[1]) %in% 0:50) stop('Supply deletion0–50.')
deletion <- as.integer(args[1])
source_root <- Sys.getenv('PD_SOURCE_ROOT')
results <- Sys.getenv('PD_RUN_ROOT')
output <- file.path(results,'05_cross_modality/primary/joint_models/geometry')
dir.create(output,recursive=TRUE,showWarnings=FALSE)
destination <- file.path(output,sprintf('delete_%02d.rds',deletion))
if(file.exists(destination))quit(save='no')

# 1. Read frozen protein/metabolite axes and standardized history features.
# Using raw protein columns instead of U0 changes the finite-probe draws,
# even if the resulting kernel is algebraically equivalent.
pin <- file.path(source_root,'intermediate/expanded_release/reference_inputs')
cm <- readRDS(file.path(pin,'metabolomics/common_geometry.rds'))
eigenvalues <- fread(file.path(pin,'metabolomics/pc_spectrum.tsv'))$eigenvalue
history <- readRDS(file.path(source_root,
 'intermediate/cross_modality/phecodex_history_exclusion/history_standardized.rds'))
stopifnot(cm$N==14833L,nrow(cm$U0)==cm$N,ncol(cm$U0)==length(cm$lambda0),
 nrow(cm$UM)==cm$N,ncol(cm$UM)==length(eigenvalues),!anyDuplicated(cm$ids))
index <- match(as.character(cm$ids),as.character(history$ids))
stopifnot(!anyNA(index),!anyDuplicated(history$ids),nrow(history$X)==length(history$ids))
H <- history$X[index,,drop=FALSE]
stopifnot(ncol(H)==290L,!is.null(colnames(H)),all(is.finite(H)))

# 2. Reproduce the original matched-cohort50-group assignment. It is not
# obtained by subsetting the full-cohort jackknife groups.
set.seed(20261007)
group <- sample(rep(1:50,length.out=cm$N))
keep <- which(deletion==0L | group!=deletion)
Q0 <- qr.Q(cm$qrC)[,seq_len(cm$qrC$rank),drop=FALSE]
qrC <- qr(Q0[keep,,drop=FALSE])
ne <- length(keep)-qrC$rank
FP <- qr.resid(qrC,sweep(cm$U0[keep,,drop=FALSE],2,sqrt(cm$lambda0),'*'))
FP <- FP/sqrt(sum(FP^2)/ne)
H <- qr.resid(qrC,H[keep,,drop=FALSE])
FM <- sweep(cm$UM[keep,,drop=FALSE],2,sqrt(eigenvalues),'*')
ids <- as.character(cm$ids[keep])

# 3. Stream the authorized SourceData GRM, project ordinary covariates and
# normalize its residual-space trace. No SNP eigendecomposition is needed
# in this preparation stage; disease-specific projections happen in fitting.
prefix <- Sys.getenv('PD_SNP_GRM_PREFIX',unset=file.path(source_root,
 'intermediate/genetics/snp_grm/grm_snp.global_proteomics_whiteBritish'))
K <- read_gcta_grm_subset(prefix,ids)
K <- residualize_kernel_inplace(K,qrC)$K
K <- (K+t(K))/2
K <- K/(sum(diag(K))/ne)
geometry <- list(ids=ids,keep=keep,N_full=cm$N,
 codes=readLines(file.path(results,'fold_jobs/codes.txt')),FP=FP,K=K,
 history=list(F=H,names=colnames(H)),metabolite_features=FM)
stopifnot(length(geometry$codes)==125L,all(is.finite(FP)),all(is.finite(FM)))
temporary <- tempfile(tmpdir=output)
saveRDS(geometry,temporary,compress=FALSE)
stopifnot(file.rename(temporary,destination))
fwrite(data.table(eid=as.character(cm$ids),group=group),
 file.path(output,'participant_groups.tsv'),sep='\t')
writeLines('Prepared-SourceData adapter: production geometry comparison still required.',
 file.path(output,'SOURCE_MAPPING_STATUS.txt'))
