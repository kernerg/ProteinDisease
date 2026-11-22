# ============================================================
# Prediction-specific hybrid cross-fitting layer
# ============================================================
# Primary prediction model:
#   * rank individual proteins in training data only;
#   * top k proteins enter as fixed effects;
#   * all remaining proteins enter one random kernel;
#   * the random-kernel fit calls the canonical bivariate unbounded low-rank
#     REML estimator on (C0, C10-C0);
#   * k is selected by nested cross-fitting inside each outer training set.
#
# Expensive spectral decompositions are persistent SourceData intermediates.
# The shared five-fold map is canonical. k=0 full-proteome geometries are
# phenotype-independent and are shared across analyses/diseases; k>0 remainder
# geometries are disease/training-fold/k specific because protein selection is
# supervised within the training data.
#
# This file contains selection/prediction/cache orchestration only. It does not
# implement a REML likelihood.

rank_proteins_training_partial_R2 <- function(Y_C0_C10, X, C) {
  qrC <- qr(C)
  y <- as.numeric(Y_C0_C10[,"C10"]-Y_C0_C10[,"C0"])
  yr <- qr.resid(qrC,y); Xr <- qr.resid(qrC,X)
  ss <- colSums(Xr^2)
  score <- as.numeric(crossprod(Xr,yr))^2/(ss*sum(yr^2))
  score[!is.finite(score)] <- -Inf
  order(-score,seq_len(ncol(X)))
}

.hybrid_md5_object <- function(x) {
  tf <- tempfile("hybrid_signature_", fileext=".rds")
  on.exit(unlink(tf), add=TRUE)
  saveRDS(x,tf,compress=FALSE)
  unname(tools::md5sum(tf))
}

hybrid_training_fold_key <- function(training_folds) {
  f <- sort(unique(as.integer(training_folds)))
  if(!length(f) || any(!is.finite(f))) stop("Invalid training folds")
  paste0("train_folds_",paste(f,collapse="_"))
}

hybrid_remainder_spectrum_file <- function(cache_root,code,training_folds,k) {
  file.path(cache_root,code,hybrid_training_fold_key(training_folds),sprintf("k_%04d",as.integer(k)),"spectrum.rds")
}

shared_full_proteome_spectrum_file_for_training_folds <- function(shared_root,all_fold_ids,training_folds) {
  allf<-sort(unique(as.integer(all_fold_ids)));trf<-sort(unique(as.integer(training_folds)))
  excluded<-setdiff(allf,trf)
  if(length(trf)==length(allf))return(file.path(shared_root,"full_sample.rds"))
  if(length(excluded)==1L)return(file.path(shared_root,paste0("training80_fold",excluded,".rds")))
  if(length(excluded)==2L)return(file.path(shared_root,paste0("training60_excluded_folds",paste(excluded,collapse="_"),".rds")))
  NULL
}

hybrid_topK_design <- function(X,C,k,ranking=NULL) {
  X<-as.matrix(X);C<-as.matrix(C);k<-as.integer(k)
  if(k<0L || k>=ncol(X)) stop("Invalid hybrid k")
  if(is.null(ranking)) stop("Hybrid design requires an explicit training-only ranking")
  ranking<-as.integer(ranking)
  if(length(ranking)!=ncol(X)||anyDuplicated(ranking)||!setequal(ranking,seq_len(ncol(X)))) stop("Malformed protein ranking")
  selected<-if(k) ranking[seq_len(k)] else integer()
  remaining<-setdiff(seq_len(ncol(X)),selected)
  A<-cbind(C,X[,selected,drop=FALSE])
  if(qr(A)$rank!=ncol(A))stop("Selected fixed-protein design is rank deficient")
  list(selected=selected,remaining=remaining,A=A)
}

hybrid_rebase_feature_spectrum <- function(spectrum,denominator) {
  sp<-spectrum
  if(is.null(sp$V)||is.null(sp$s))stop("Malformed feature spectrum: missing V/s")
  if(!is.finite(denominator)||denominator<=0)stop("Invalid spectrum denominator")
  sp$denominator<-as.numeric(denominator)
  sp$lambda<-as.numeric(sp$s)^2/as.numeric(denominator)
  sp$rank<-length(sp$s)
  sp
}

.hybrid_compact_spectrum <- function(sp) {
  # Xr is inexpensive to reconstruct from frozen X/C but enormous to persist.
  # V+s are the expensive eigendecomposition we want to cache.
  sp$Xr <- NULL
  sp
}

hybrid_validate_cached_spectrum <- function(sp,X,C,design,denominator,eid,training_folds,code,k) {
  if(is.null(sp)||is.null(sp$V)||is.null(sp$s)||is.null(sp$lambda)||is.null(sp$cache_metadata))return(FALSE)
  md<-sp$cache_metadata
  req<-c("format_version","code","k","training_folds","n_train","n_total_proteins","n_random_proteins",
         "selected_protein_names","selected_protein_signature","remaining_protein_signature","training_eid_signature",
         "ordinary_fixed_effect_signature","fixed_design_rank","kernel_denominator","ranking_method")
  if(!all(req%in%names(md)))return(FALSE)
  if(as.integer(md$format_version)!=1L||as.character(md$code)!=as.character(code)||as.integer(md$k)!=as.integer(k))return(FALSE)
  if(!identical(as.integer(md$training_folds),sort(unique(as.integer(training_folds)))))return(FALSE)
  if(as.integer(md$n_train)!=nrow(X)||as.integer(md$n_total_proteins)!=ncol(X)||as.integer(md$n_random_proteins)!=length(design$remaining))return(FALSE)
  selected_names<-colnames(X)[design$selected];remaining_names<-colnames(X)[design$remaining]
  if(!identical(as.character(md$selected_protein_names),as.character(selected_names)))return(FALSE)
  if(!identical(as.character(md$selected_protein_signature),.hybrid_md5_object(selected_names)))return(FALSE)
  if(!identical(as.character(md$remaining_protein_signature),.hybrid_md5_object(remaining_names)))return(FALSE)
  if(!identical(as.character(md$training_eid_signature),.hybrid_md5_object(as.character(eid))))return(FALSE)
  if(!identical(as.character(md$ordinary_fixed_effect_signature),.hybrid_md5_object(colnames(C))))return(FALSE)
  if(as.integer(md$fixed_design_rank)!=qr(design$A)$rank)return(FALSE)
  if(!isTRUE(all.equal(as.numeric(md$kernel_denominator),as.numeric(denominator),tolerance=0)))return(FALSE)
  if(as.character(md$ranking_method)!="training_partial_R2_D0_10_conditional_on_ordinary_fixed_effects")return(FALSE)
  if(nrow(sp$V)!=length(design$remaining)||ncol(sp$V)!=length(sp$s)||length(sp$lambda)!=length(sp$s))return(FALSE)
  if(!isTRUE(all.equal(as.numeric(sp$lambda),as.numeric(sp$s)^2/as.numeric(denominator),tolerance=1e-10)))return(FALSE)
  TRUE
}

hybrid_build_cached_remainder_spectrum <- function(X,C,design,denominator,eid,training_folds,code,k,cache_file) {
  sp<-bivariate_unbounded_feature_spectrum(X[,design$remaining,drop=FALSE],qr(design$A),denominator=denominator)
  sp<-.hybrid_compact_spectrum(sp)
  selected_names<-colnames(X)[design$selected];remaining_names<-colnames(X)[design$remaining]
  sp$cache_metadata<-list(
    format_version=1L,
    object_type="prediction_hybrid_topK_fixed_remainder_spectral_geometry",
    code=as.character(code),
    k=as.integer(k),
    training_folds=sort(unique(as.integer(training_folds))),
    n_train=nrow(X),
    n_total_proteins=ncol(X),
    n_random_proteins=length(design$remaining),
    selected_protein_names=as.character(selected_names),
    selected_protein_signature=.hybrid_md5_object(selected_names),
    remaining_protein_signature=.hybrid_md5_object(remaining_names),
    training_eid_signature=.hybrid_md5_object(as.character(eid)),
    ordinary_fixed_effect_signature=.hybrid_md5_object(colnames(C)),
    fixed_design_rank=qr(design$A)$rank,
    kernel_denominator=as.numeric(denominator),
    ranking_method="training_partial_R2_D0_10_conditional_on_ordinary_fixed_effects",
    fitted_basis="D0_10=C10-C0,C0",
    note="V+s are persisted; Xr is reconstructed from frozen SourceData to avoid duplicating very large matrices"
  )
  dir.create(dirname(cache_file),recursive=TRUE,showWarnings=FALSE)
  tmp<-paste0(cache_file,".tmp.",Sys.getpid())
  saveRDS(sp,tmp,compress=FALSE)
  if(!file.rename(tmp,cache_file)){unlink(tmp);stop("Failed atomic write of hybrid spectrum: ",cache_file)}
  sp
}

hybrid_load_shared_full_proteome_spectrum <- function(shared_file,X,C,denominator,eid,training_folds) {
  if(is.null(shared_file)||!file.exists(shared_file))return(NULL)
  sp<-tryCatch(readRDS(shared_file),error=function(e)NULL);if(is.null(sp))return(NULL)
  if(is.null(sp$V)||is.null(sp$s))return(NULL)
  # Shared full-proteome geometry was saved with its own scale. V+s are scale
  # independent; rebase lambda to the prediction kernel denominator.
  if(nrow(sp$V)!=ncol(X)||ncol(sp$V)!=length(sp$s))return(NULL)
  if(!is.null(sp$eid)&&!identical(as.character(sp$eid),as.character(eid)))return(NULL)
  if(!is.null(sp$fixed_rank)&&as.integer(sp$fixed_rank)!=qr(C)$rank)return(NULL)
  hybrid_rebase_feature_spectrum(.hybrid_compact_spectrum(sp),denominator)
}

get_or_build_hybrid_remainder_spectrum <- function(X,C,k,ranking,denominator,eid,training_folds,cache_root,code,
                                                   shared_full_spectrum_file=NULL,allow_build=TRUE) {
  X<-as.matrix(X);C<-as.matrix(C);eid<-as.character(eid);k<-as.integer(k)
  if(nrow(X)!=nrow(C)||nrow(X)!=length(eid))stop("Hybrid spectrum X/C/eid mismatch")
  design<-hybrid_topK_design(X,C,k,ranking)
  # k=0 can reuse a phenotype-independent shared full-proteome spectrum when
  # that exact training subset is available (outer 80% and shared inner 60%).
  if(k==0L&&!is.null(shared_full_spectrum_file)){
    shared<-hybrid_load_shared_full_proteome_spectrum(shared_full_spectrum_file,X,C,denominator,eid,training_folds)
    if(!is.null(shared))return(list(spectrum=shared,design=design,source="shared_full_proteome_spectrum",cache_file=shared_full_spectrum_file))
  }
  cf<-hybrid_remainder_spectrum_file(cache_root,code,training_folds,k)
  if(file.exists(cf)){
    sp<-tryCatch(readRDS(cf),error=function(e)NULL)
    if(hybrid_validate_cached_spectrum(sp,X,C,design,denominator,eid,training_folds,code,k))
      return(list(spectrum=sp,design=design,source="prediction_hybrid_sourcedata_cache",cache_file=cf))
    message("Ignoring incompatible hybrid spectrum and rebuilding: ",cf)
  }
  if(!allow_build)stop("Missing compatible hybrid spectrum: ",cf)
  sp<-hybrid_build_cached_remainder_spectrum(X,C,design,denominator,eid,training_folds,code,k,cf)
  list(spectrum=sp,design=design,source="built_prediction_hybrid_sourcedata_cache",cache_file=cf)
}

fit_hybrid_topK_fixed_remainder_unbounded <- function(Y_C0_C10,X,C,k,denominator,maxit=4000L,ranking=NULL,spectrum_bundle=NULL) {
  stopifnot(nrow(Y_C0_C10)==nrow(X),nrow(C)==nrow(X),ncol(Y_C0_C10)==2L,k>=0L,k<ncol(X))
  if(is.null(ranking))ranking<-rank_proteins_training_partial_R2(Y_C0_C10,X,C)
  design<-hybrid_topK_design(X,C,k,ranking)
  selected<-design$selected;remaining<-design$remaining;A<-design$A
  if(!is.null(spectrum_bundle)){
    sp<-if(is.list(spectrum_bundle)&&!is.null(spectrum_bundle$spectrum))spectrum_bundle$spectrum else spectrum_bundle
    rr<-fit_bivariate_unbounded_feature_blup_from_spectrum(
      Y_C0_C10=Y_C0_C10,X=X[,remaining,drop=FALSE],C=A,spectrum=sp,maxit=maxit,
      metadata=list(prediction_hybrid_k=as.integer(k),prediction_random_proteins=length(remaining),precomputed_prediction_spectrum=TRUE)
    )
  } else {
    rr<-fit_bivariate_unbounded_feature_blup(
      Y_C0_C10=Y_C0_C10,X=X[,remaining,drop=FALSE],C=A,denominator=denominator,maxit=maxit,
      metadata=list(prediction_hybrid_k=as.integer(k),prediction_random_proteins=length(remaining))
    )
  }
  # Recover fixed-effect coefficients after accounting for the remainder score.
  bf<-qr.coef(qr(A),Y_C0_C10-X[,remaining,drop=FALSE]%*%rr$beta_cumulative)
  beta_cum<-matrix(0,ncol(X),2L,dimnames=list(colnames(X),c("C0","C10")))
  beta_cum[remaining,]<-rr$beta_cumulative
  if(k)beta_cum[selected,]<-bf[ncol(C)+seq_len(k),,drop=FALSE]
  beta_incident<-as.numeric(beta_cum%*%c(-1,1))
  if(any(!is.finite(beta_incident)))stop("Non-finite hybrid coefficients")
  list(beta_cumulative=beta_cum,beta_incident=beta_incident,selected=selected,selected_names=colnames(X)[selected],remaining=remaining,
       fixed_coefficients=bf,random_fit=rr,ranking=ranking,k=as.integer(k),
       spectrum_source=if(is.null(spectrum_bundle))"computed_inline" else if(!is.null(spectrum_bundle$source))spectrum_bundle$source else "precomputed",
       spectrum_file=if(!is.null(spectrum_bundle$cache_file))spectrum_bundle$cache_file else NA_character_,
       estimator="hybrid_topK_fixed__remainder_bivariate_unbounded_lowrank_REML_C0_C10minusC0")
}

predict_hybrid_topK_fixed_remainder_unbounded <- function(fit,X) as.numeric(X%*%fit$beta_incident)

select_hybrid_k_nested <- function(Y,X,C,inner_fold,k_grid,denominator,maxit=4000L,partial_r2_fun,
                                   sample_eid=NULL,code=NULL,cache_root=NULL,shared_full_cache_root=NULL,all_fold_ids=NULL) {
  grid<-sort(unique(as.integer(k_grid)))
  if(!0L%in%grid||any(grid<0L)||any(grid>=ncol(X)))stop("Invalid hybrid k grid")
  if(is.null(sample_eid))sample_eid<-as.character(seq_len(nrow(Y)))
  pred<-matrix(NA_real_,nrow(Y),length(grid));diagnostics<-list();ii<-0L
  for(f in sort(unique(inner_fold))){
    tr<-which(inner_fold!=f);va<-which(inner_fold==f);train_folds<-sort(unique(as.integer(inner_fold[tr])))
    ranking<-rank_proteins_training_partial_R2(Y[tr,,drop=FALSE],X[tr,,drop=FALSE],C[tr,,drop=FALSE])
    shared_file<-NULL
    if(!is.null(shared_full_cache_root)&&!is.null(all_fold_ids)){
      shared_file<-shared_full_proteome_spectrum_file_for_training_folds(shared_full_cache_root,all_fold_ids,train_folds)
      if(0L%in%grid&&(is.null(shared_file)||!file.exists(shared_file)))
        stop("Missing shared k=0 full-proteome spectrum for training folds ",paste(train_folds,collapse=","),
             "; run 40_prediction_prepare_shared_spectra first")
    }
    for(j in seq_along(grid)){
      bundle<-NULL
      if(!is.null(cache_root)&&!is.null(code))bundle<-tryCatch(get_or_build_hybrid_remainder_spectrum(
        X=X[tr,,drop=FALSE],C=C[tr,,drop=FALSE],k=grid[j],ranking=ranking,denominator=denominator,
        eid=sample_eid[tr],training_folds=train_folds,cache_root=cache_root,code=code,shared_full_spectrum_file=shared_file),error=function(e)e)
      z<-if(inherits(bundle,"error"))bundle else tryCatch(fit_hybrid_topK_fixed_remainder_unbounded(
        Y[tr,,drop=FALSE],X[tr,,drop=FALSE],C[tr,,drop=FALSE],grid[j],denominator,maxit,ranking,spectrum_bundle=bundle),error=function(e)e)
      good<-!inherits(z,"error")
      if(good)pred[va,j]<-predict_hybrid_topK_fixed_remainder_unbounded(z,X[va,,drop=FALSE])
      ii<-ii+1L
      diagnostics[[ii]]<-data.frame(inner_fold=f,training_folds=paste(train_folds,collapse=","),k=grid[j],fit_ok=good,
                                    error=if(good)"" else conditionMessage(z),nll=if(good)z$random_fit$fit$nll else NA_real_,
                                    spectrum_source=if(good)z$spectrum_source else NA_character_,
                                    spectrum_file=if(good)z$spectrum_file else NA_character_,stringsAsFactors=FALSE)
    }
  }
  y<-as.numeric(Y[,"C10"]-Y[,"C0"])
  r2<-vapply(seq_along(grid),function(j)if(any(!is.finite(pred[,j])))NA_real_ else partial_r2_fun(y,pred[,j],C)$r2,numeric(1))
  if(!is.finite(r2[match(0L,grid)]))stop("Full-proteome unbounded REML failed inner validation")
  valid<-which(is.finite(r2));chosen<-valid[order(-r2[valid],grid[valid])][1]
  list(k=grid[chosen],scores=data.frame(k=grid,inner_partial_R2=r2),diagnostics=do.call(rbind,diagnostics))
}
