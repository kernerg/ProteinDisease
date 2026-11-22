#!/usr/bin/env Rscript
# Learning curves for the Figure 4c comparison. Refit the same nested BLUP+FE
# method at smaller training sizes; keep each original held-out fold intact.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 7L) stop("Usage: fit.R study_results package_root sparse_score_root CODE FRACTION output_root seed")
study <- normalizePath(args[1], mustWork=TRUE)
code_root <- normalizePath(args[2], mustWork=TRUE)
sparse_root <- normalizePath(args[3], mustWork=TRUE)
disease_code <- args[4]
fraction <- as.numeric(args[5])
output_root <- args[6]
seed <- as.integer(args[7])
stopifnot(grepl('^[A-Z][0-9]{2}$',disease_code),fraction %in% c(.25,.5,.75),is.finite(seed))
output <- file.path(output_root,sprintf('fraction_%02d',round(fraction*100)),disease_code)
dir.create(output,recursive=TRUE,showWarnings=FALSE)
if (file.exists(file.path(output,'COMPLETE'))) quit(save='no')

# 1. Load the exact production REML and hybrid-selection implementations.
# New sampling requires new subset-specific spectra; full-training spectra
# are not valid for these rows. Persist each fraction's spectra for resume.
e <- new.env(parent=baseenv())
legacy_root <- file.path(code_root, 'shared/legacy')
sys.source(file.path(legacy_root,'config.R'),e)
cfg <- as.list(e)
for (file in c('lowrank_multivariate_reml.R','unbounded_lowrank_reml.R',
               'bivariate_unbounded_lowrank_reml_feature_blup.R')) {
  source(file.path(legacy_root,'core/model',file))
}
source(file.path(legacy_root,'paper/04_prediction/prediction_metrics.R'))
engine <- file.path(code_root,'04_prediction/primary/hybrid_topK_fixed_remainder_bivariate_unbounded_lowrank_reml_engine.R')
source(engine)
input <- file.path(study,'04_prediction/primary/crossfit/model_inputs',disease_code,'baseline_incident_C0_C10.rds')
obj <- readRDS(input)
Y <- obj$Y_cumulative
C <- obj$C
fold <- as.integer(obj$fold)
y <- obj$D0_10
stopifnot(identical(colnames(Y),c('C0','C10')),setequal(fold,1:5),
          all(y==Y[,'C10']-Y[,'C0']),nrow(C)==nrow(Y))
proteins <- readRDS(obj$canonical_X)
X <- proteins[obj$canonical_row_index,,drop=FALSE]
rm(proteins);gc()
stopifnot(nrow(X)==length(y),ncol(X)==obj$P,all(is.finite(X)))
clinical_columns <- grepl('^(AGE|AGE2|BMI)$|^SEX|^SMOKING_STATUS|^ALCOHOL_DRINKER_STATUS|^target_',colnames(C)) |
  vapply(seq_len(ncol(C)),function(j)all(C[,j]==1),logical(1))
B <- C[,clinical_columns,drop=FALSE]
stopifnot(all(c('AGE','AGE2','BMI')%in%colnames(B)),!any(grepl('BLOOD_PC',colnames(B))))

# 2. Use a deterministic random ordering within each original fold and
# baseline/incident disease-status stratum. The 25/50/75% subsets are nested.
# For outer fold f, only selected participants OUTSIDE f enter any fitting.
# Every participant in f is evaluated, regardless of the sampling mask.
selected <- rep(FALSE,length(y))
stratum <- interaction(fold,Y[,'C0'],Y[,'C10'],drop=TRUE)
for (level in levels(stratum)) {
  indices <- which(stratum==level)
  set.seed(seed + match(level,levels(stratum)))
  ordered <- indices[sample.int(length(indices))]
  count <- max(1L,floor(fraction*length(indices)))
  selected[head(ordered,count)] <- TRUE
}
fwrite(data.table(eid=as.character(obj$eid),fold=fold,selected=selected),
       file.path(output,'training_membership.tsv.gz'),sep='\t')

# 3. Published CZ protein weights remain fixed. Only the clinical regression,
# score coefficient and training-only choice among mapped signatures are refit.
score_files <- list.files(sparse_root,pattern='^score_[0-9]+[.]rds$',full.names=TRUE)
stopifnot(length(score_files)>=26L)
scores <- lapply(score_files,readRDS)
scores <- Filter(function(score)identical(as.character(score$code),disease_code),scores)
stopifnot(length(scores)>0L)
S <- do.call(cbind,lapply(scores,function(score) {
  indices <- match(as.character(obj$eid),as.character(score$eid))
  stopifnot(!anyNA(indices))
  as.numeric(score$score[indices])
}))
colnames(S) <- vapply(scores,function(score)as.character(score$cz_disease),character(1))
ols <- function(design,outcome) {
  beta <- qr.coef(qr(design),outcome)
  beta[is.na(beta)] <- 0
  beta
}
cache <- file.path(output_root,'intermediates',sprintf('fraction_%02d',round(fraction*100)))
methods <- c('baseline','baseline_HYBRID','baseline_sparse')
predictions <- matrix(NA_real_,length(y),length(methods),dimnames=list(NULL,methods))
choices <- list()

# 4. Re-select the hybrid protein count by nested CV using only the smaller
# outer training set, then fit it once on that set and predict the full test fold.
for (outer_fold in 1:5) {
  training <- which(selected & fold!=outer_fold)
  testing <- which(fold==outer_fold)
  checkpoint <- file.path(output,paste0('outer_fold_',outer_fold,'.rds'))
  if (file.exists(checkpoint)) {
    saved <- readRDS(checkpoint)
    stopifnot(identical(saved$training_eid,as.character(obj$eid[training])),
              identical(saved$testing_eid,as.character(obj$eid[testing])))
  } else {
    message(disease_code,' fraction ',fraction,' outer fold ',outer_fold,' Ntrain=',length(training))
    selection <- select_hybrid_k_nested(
      Y[training,,drop=FALSE],X[training,,drop=FALSE],C[training,,drop=FALSE],fold[training],
      as.integer(cfg$PREDICTION_HYBRID_K_GRID),obj$kernel_denominator,
      cfg$PREDICTION_BIVARIATE_MAXIT,compute_partial_r2,
      sample_eid=obj$eid[training],code=disease_code,cache_root=cache,
      shared_full_cache_root=NULL,all_fold_ids=NULL
    )
    ranking <- rank_proteins_training_partial_R2(Y[training,,drop=FALSE],X[training,,drop=FALSE],C[training,,drop=FALSE])
    spectrum <- get_or_build_hybrid_remainder_spectrum(
      X=X[training,,drop=FALSE],C=C[training,,drop=FALSE],k=selection$k,ranking=ranking,
      denominator=obj$kernel_denominator,eid=obj$eid[training],training_folds=fold[training],
      cache_root=cache,code=disease_code,shared_full_spectrum_file=NULL
    )
    fitted <- fit_hybrid_topK_fixed_remainder_unbounded(
      Y[training,,drop=FALSE],X[training,,drop=FALSE],C[training,,drop=FALSE],selection$k,
      obj$kernel_denominator,cfg$PREDICTION_BIVARIATE_MAXIT,ranking,spectrum_bundle=spectrum
    )
    protein_score <- predict_hybrid_topK_fixed_remainder_unbounded(fitted,X)
    baseline_beta <- ols(B[training,,drop=FALSE],y[training])
    hybrid_beta <- ols(B[training,,drop=FALSE],y[training]-protein_score[training])
    sparse_fits <- lapply(seq_len(ncol(S)),function(k) {
      design <- cbind(B,protein_score=S[,k])
      beta <- ols(design[training,,drop=FALSE],y[training])
      list(beta=beta,train_mse=mean((y[training]-design[training,,drop=FALSE]%*%beta)^2),
           testing=drop(design[testing,,drop=FALSE]%*%beta))
    })
    sparse_choice <- which.min(vapply(sparse_fits,function(fit)fit$train_mse,numeric(1)))
    predicted <- cbind(
      baseline=drop(B[testing,,drop=FALSE]%*%baseline_beta),
      baseline_HYBRID=protein_score[testing]+drop(B[testing,,drop=FALSE]%*%hybrid_beta),
      baseline_sparse=sparse_fits[[sparse_choice]]$testing
    )
    saved <- list(training_eid=as.character(obj$eid[training]),testing_eid=as.character(obj$eid[testing]),
                  predictions=predicted,n_train=length(training),selected_k=selection$k,
                  sparse_signature=colnames(S)[sparse_choice],inner_validation=selection$scores,
                  inner_diagnostics=selection$diagnostics,protein_coefficients=fitted$beta_cumulative,
                  baseline_beta=baseline_beta,hybrid_beta=hybrid_beta,sparse_beta=sparse_fits[[sparse_choice]]$beta)
    stopifnot(all(is.finite(predicted)))
    temporary <- paste0(checkpoint,'.tmp')
    saveRDS(saved,temporary,compress=FALSE)
    stopifnot(file.rename(temporary,checkpoint))
  }
  predictions[testing,] <- saved$predictions
  choices[[as.character(outer_fold)]] <- data.table(outer_fold=outer_fold,n_train=saved$n_train,
    n_test=length(testing),selected_k=saved$selected_k,sparse_signature=saved$sparse_signature)
}
stopifnot(all(is.finite(predictions)))

# 5. Use the SAME full evaluation participants and marginal interval multiplier
# at every training size. This isolates training-size effects on total prediction.
p <- mean(y)
derivative <- dnorm(qnorm(1-mean(Y[,'C10'])))-dnorm(qnorm(1-mean(Y[,'C0'])))
multiplier <- p*(1-p)/derivative^2
observed <- drop(cor(y,predictions))^2
point <- data.table(code=disease_code,fraction=fraction,seed=seed,method=methods,N=length(y),
                    n_incident=sum(y),mean_training_N=mean(vapply(choices,function(x)x$n_train,numeric(1))),
                    R2_observed=observed,R2_liability=observed*multiplier,marginal_multiplier=multiplier)
fwrite(point,file.path(output,'point_estimates.tsv'),sep='\t')
fwrite(rbindlist(choices),file.path(output,'outer_fold_choices.tsv'),sep='\t')
saveRDS(list(code=disease_code,y=y,pred=predictions,fold=fold,eid=as.character(obj$eid),
             fraction=fraction,seed=seed),file.path(output,'evaluation.rds'),compress=FALSE)
fwrite(data.table(input=c(input,engine,file.path(code_root,'config.R')),
                  md5=unname(tools::md5sum(c(input,engine,file.path(code_root,'config.R'))))),
       file.path(output,'input_provenance.tsv'),sep='\t')
writeLines(c('Same production BLUP+FE algorithm, k grid, published CZ weights and clinical regression as Figure 4c.',
 'Training subsets nested at 25%, 50% and 75% within each original fold/status stratum; full outer test folds retained.',
 'Protein preprocessing and selected medication classes frozen as in the primary study; all outcome-dependent fitting uses training participants only.',
 'New subset-specific spectra use their own fraction directory and participant signatures; full-training spectra are not reused.',
 'Clinical-inclusive R2 uses the same marginal interval calibration at every size.',
 'One seeded nested subsampling path; frozen-score uncertainty does not include between-training-sample variability.'),
 file.path(output,'PROVENANCE.txt'))
writeLines('All five nested outer fits and untouched test predictions complete',file.path(output,'COMPLETE'))
print(point)
