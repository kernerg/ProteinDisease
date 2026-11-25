#!/usr/bin/env Rscript
# Independent one-kernel REML controls for the retained earlier-design moment fit.
# Run one disease per task; use the same outcomes, feature axes and calibration.
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'shared/section_paths.R'))
pd_require_compute()
pd_load_primary()
pd_work_directory('05_cross_modality/secondary/prior_design_controls')
suppressPackageStartupMessages(library(data.table))
e <- new.env(parent=baseenv())
sys.source(pd_code_file('shared/legacy/config.R'),e)
cfg <- as.list(e)
reference <- pd_source_file('intermediate/cross_modality/prior_design_validation')
code <- commandArgs(TRUE)[1]
stopifnot(code %in% readLines(pd_result_file('fold_jobs/codes.txt')))
c <- readRDS(file.path(reference,'common_geometry.rds'))
history <- readRDS(file.path(reference,'history_features.rds'))
o <- readRDS(pd_source_file('intermediate/cross_modality/gaussian_validation/geometry.rds'))
trait <- readRDS(file.path(cfg$DISEASE_TRAIT_ROOT,paste0(code,'.rds')))
j <- match(c$ids,as.character(trait$eid))
stopifnot(!anyNA(j))
raw <- cbind(D0_10=trait$C10[j]-trait$C0[j],C0=trait$C0[j])
Y <- qr.resid(c$qrC,raw)
YY <- crossprod(Y)
scale <- fread(file.path(reference,'liability_calibration.tsv'))
target_code <- code
s <- scale[code==target_code]
stopifnot(nrow(s)==1L,abs(s$sample_fraction-mean(raw[,1]))<1e-10)
fac <- s$scale/(s$sample_fraction*(1-s$sample_fraction))

# Direct REML uses the same shared production likelihood as primary PDV.
fit_reference <- function(label,lambda,Z) {
  yp <- YY-crossprod(Z)
  input <- list(Z=Z,Yperp=(yp+t(yp))/2,lambda=lambda,
    n_perp=c$ne0-length(lambda),A_removed=matrix(0,length(lambda),0),
    Q_fixed=matrix(0,length(lambda),0),metadata=list(n=c$N,traits=c('D0_10','C0'),
      mode='full',k=0L,model_D=TRUE))
  result <- fit_unbounded_reml_direct_psd(input,target_dims=1L,maxit=4000L)$fit
  if (!isTRUE(result$fit_ok)) result <- fit_unbounded_reml_fullK(
      input,reference_fit=result,target_dims=1L,maxit=16000L)
  stopifnot(isTRUE(result$fit_ok))
  data.table(code=code,component=label,REML=fac*result$Sigma_P[1,1]*sum(lambda)/c$ne0)
}
protein <- fit_reference('protein',c$lambda0,crossprod(c$U0,Y))
projected <- readRDS(pd_source_file('intermediate/cross_modality/nightingale/bivariate_lowrank_geometry/disease_projections',paste0(code,'.rds')))
T <- matrix(c(-1,1,1,0),2,2)
snp <- fit_reference('snp',o$lambdaG,as.matrix(projected$Z$snp)%*%T)
retained <- readLines(pd_source_file('intermediate/expanded_release/reference_inputs/disease_history',code,'retained_history_features.txt'))
k <- match(retained,history$names)
stopifnot(!anyNA(k))
F <- history$F[,k,drop=FALSE]
F <- F/sqrt(sum(F^2)/c$ne0)
ee <- eigen(crossprod(F),symmetric=TRUE)
keep <- which(ee$values>max(ee$values)*1e-10)
Z <- crossprod(ee$vectors[,keep,drop=FALSE],crossprod(F,Y))/sqrt(ee$values[keep])
disease_history <- fit_reference('history',ee$values[keep],Z)

# A fixed-PC control has the same OLS/noise-subtraction definition on both sides.
Q <- c$UM[,1:27,drop=FALSE]
beta <- qr.coef(qr(Q),Y)
residual <- qr.resid(qr(Q),Y)
E <- crossprod(residual)/(c$ne0-27)
metabolomics <- data.table(code=code,component='metabolomics',
 REML=fac*(sum((Q%*%beta[,1])^2)-27*E[1,1])/c$ne0)
dir.create('reml_reference',showWarnings=FALSE)
fwrite(rbind(protein,snp,disease_history,metabolomics),
       file.path('reml_reference',paste0(code,'.tsv')),sep='\t')
