suppressPackageStartupMessages(library(data.table))
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT', unset=Sys.getenv("PD_EXPANDED_CODE_ROOT")), 'shared/legacy_helpers/grm_helpers.R'))
Sys.setenv(PROTEINDISEASE_PAPER_PACKAGE_ROOT=Sys.getenv("CANONICAL_PAPER_ROOT"))
env <- new.env(parent=baseenv())
sys.source(file.path(Sys.getenv("CANONICAL_PAPER_ROOT"), "workflow/secondary/config.R"),env)
config <- as.list(env)
id <- as.integer(commandArgs(TRUE)[1])
stopifnot(id %in% 0:50)
dest <- file.path('05_cross_modality/primary/protein_snp_comparison/geometry',sprintf('%02d.rds',id))
if (file.exists(dest)) quit(save='no')
a <- readRDS('05_cross_modality/primary/protein_snp_comparison/inputs.rds')
keep <- which(id==0L | a$group!=id)
ids <- a$eid[keep]
q <- qr(a$C[keep,,drop=FALSE])
ne <- length(keep)-q$rank
if (id==0L && file.exists(config$ANNEX_TEMPORAL_SNP_CACHE)) {
  cached <- readRDS(config$ANNEX_TEMPORAL_SNP_CACHE)
  stopifnot(identical(as.character(cached$eid),ids),cached$n_eff==ne,
            max(abs(qr.resid(q,qr.Q(cached$qrC))))<1e-7)
  U <- cached$U
  lambda <- cached$lambda
  rm(cached)
  gc()
} else {
  K <- read_gcta_grm_subset(Sys.getenv("PD_SNP_GRM_PREFIX", unset = file.path(Sys.getenv("PD_SOURCE_ROOT"), "intermediate/genetics/snp_grm/grm_snp.global_proteomics_whiteBritish")), ids)
  K <- residualize_kernel_inplace(K,q)$K
  K <- K/(sum(diag(K))/ne)
  e <- eigen(K,symmetric=TRUE)
  rm(K)
  gc()
  tol <- max(abs(e$values))*length(ids)*.Machine$double.eps
  stopifnot(min(e$values)>-max(1e-8*max(abs(e$values)),100*tol))
  positive <- which(e$values>tol)
  if (length(positive)>ne) positive <- positive[seq_len(ne)]
  lambda <- e$values[positive]
  U <- e$vectors[,positive,drop=FALSE]
  rm(e)
  gc()
}
stopifnot(length(lambda)==ne,abs(sum(lambda)/ne-1)<1e-7)
check <- unique(round(seq(1,length(lambda),length.out=64)))
stopifnot(max(abs(crossprod(U[,check,drop=FALSE])-diag(length(check))))<1e-6,
          max(abs(crossprod(qr.Q(q),U[,check,drop=FALSE])))<1e-6)
Z <- crossprod(U,qr.resid(q,a$Y[keep,,drop=FALSE]))
X <- crossprod(U,qr.resid(q,a$extra[keep,,drop=FALSE]))
N <- length(keep)
weights <- vapply(seq_along(a$codes),function(i)sum(a$Y[keep,2L*i-1L]),numeric(1))
result <- list(replicate=id,N=N,n_eff=ne,codes=a$codes,lambda=lambda,Z=Z,
               X=X,selected=a$selected,n_incident=weights,
               baseline_covariate_rank=q$rank)
saveRDS(result,paste0(dest,'.tmp'),compress=FALSE)
stopifnot(file.rename(paste0(dest,'.tmp'),dest))
cat('Completed shared SNP geometry',id,'N',N,'\n')
