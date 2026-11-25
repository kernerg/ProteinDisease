#!/usr/bin/env Rscript
# A small SourceData replay for the retained random-panel analysis.
# This is a validation example, not a new panel-selection or fitting campaign.
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'), 'shared/section_paths.R'))
pd_require_compute()
pd_load_primary()
suppressPackageStartupMessages(library(data.table))
e <- new.env(parent=baseenv())
sys.source(pd_code_file('shared/legacy/config.R'),e)
cfg <- as.list(e)
base <- file.path(cfg$INTERMEDIATE_DATA_ROOT,'pdv/bivariate_unbounded_lowrank_reml_group_jackknife/50groups_seed20261007')
frozen <- readRDS(file.path(base,'frozen.rds'))
cal <- readRDS(file.path(base,'calibration_v2/inputs.rds'))
reference <- pd_source_file('intermediate/secondary/random_protein_panels')
manifest <- fread(file.path(reference,'panel_manifest.tsv'))
members <- fread(file.path(reference,'panel_membership.tsv'))
panel <- manifest[size==1500]$panel_id[1]
selected <- members[panel_id==panel][order(draw_order)]$protein
code <- 'A09'

# Use the original ordinary-covariate design and per-panel trace normalization.
# This supporting analysis retains that stated earlier design.
X0 <- readRDS(file.path(cfg$INPUT_BUILD_ROOT,'01_canonical_proteome/X_normalized_unresidualized.rds'))
index <- match(as.character(frozen$eid),rownames(X0))
stopifnot(!anyNA(index),length(selected)==1500L)
C <- frozen$C
X <- X0[index, selected, drop=FALSE]
rm(X0); gc()
q <- qr(C)
ne <- nrow(C)-ncol(C)
F <- qr.resid(q,X)/sqrt(ncol(X))
F <- F/sqrt(sum(F^2)/ne)
g <- geometry(F,C)
Y <- cal$Y[[code]][,c('C0','C10'),drop=FALSE]
yr <- qr.resid(q,Y)
Z <- crossprod(g$U,yr)
yp <- crossprod(yr)-crossprod(Z)
yp <- (yp+t(yp))/2
colnames(Z) <- c('C0','C10')
dimnames(yp) <- list(c('C0','C10'),c('C0','C10'))
input <- list(Z=Z,Yperp=yp,lambda=g$lambda,n_perp=g$n_perp,
 A_removed=matrix(numeric(0),length(g$lambda),0),
 Q_fixed=matrix(numeric(0),length(g$lambda),0),
 metadata=list(code=code,model_type='bivariate',traits=c('C0','C10'),
               mode='full',k=0L,n=nrow(C),n_eff=ne,kernel_trace_remainder=sum(g$lambda)/ne))
fit <- fit_bivariate_unbounded_lowrank_reml(input,maxit=4000L)
stopifnot(isTRUE(fit$fit$fit_ok))
vp <- sum(g$lambda)/ne*fit$fit$Sigma_P[1,1]
ve <- fit$fit$Sigma_E[1,1]
scale <- fread(file.path(reference,'scale_registry.tsv'))[
 replicate==0 & code=='A09' & interval=='0-10 years']
stopifnot(nrow(scale)==3L)
result <- scale[,.(panel_id=panel,code='A09',liability_model,estimate=scale*vp/(vp+ve))]
old <- fread(pd_result_file('02_pdv/secondary/random_panel_size/random_panel_point_estimates.tsv'))[
 panel_id==panel & code=='A09']
comparison <- merge(result,old[,.(panel_id,code,liability_model,reference_estimate=estimate)],
 by=c('panel_id','code','liability_model'))
comparison[,difference:=estimate-reference_estimate]
out <- pd_result_file('provenance/canonical_completion_nov25/secondary_examples')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
fwrite(comparison,file.path(out,'random_panel.tsv'),sep='\t')
stopifnot(nrow(comparison)==3L,max(abs(comparison$difference))<1e-4)
cat('PASS: SourceData random-panel replay; maximum PDV difference ',max(abs(comparison$difference)),'\n')
