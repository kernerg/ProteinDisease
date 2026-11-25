# Honest calibration scores: outer test and inner validation outcomes are excluded
# from protein ranking, REML fitting and K selection for their calibration score.
for(nm in c('lowrank_multivariate_reml.R','unbounded_lowrank_reml.R','bivariate_unbounded_lowrank_reml_feature_blup.R'))source(file.path(PACKAGE_ROOT,'core/model',nm))
source(file.path(PACKAGE_ROOT,'paper/04_prediction/prediction_metrics.R'))
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'04_prediction/primary/hybrid_topK_fixed_remainder_bivariate_unbounded_lowrank_reml_engine.R'))
Y<-d$Y_cumulative;allfolds<-sort(unique(fold));grid<-as.integer(PREDICTION_HYBRID_K_GRID);den<-d$full_kernel_denominator
ccache<-file.path(out,'inner_coefficients');dir.create(ccache,recursive=TRUE,showWarnings=FALSE)
privatecache<-file.path(out,'temporary_spectra');dir.create(privatecache,showWarnings=FALSE)
getcoef<-function(training_folds,k){
 key<-paste(sort(training_folds),collapse='_');file<-file.path(ccache,paste0('train_',key,'_k',k,'.rds'))
 if(file.exists(file))return(readRDS(file))
 ii<-which(fold%in%training_folds);stopifnot(length(ii)>0)
 rank<-rank_proteins_training_partial_R2(Y[ii,,drop=FALSE],X[ii,,drop=FALSE],C[ii,,drop=FALSE])
 shared<-shared_full_proteome_spectrum_file_for_training_folds(SHARED_FULL_PROTEOME_FOLD_SPECTRA_ROOT,allfolds,training_folds)
 if(is.null(shared)||!file.exists(shared))shared<-NULL
 bundle<-get_or_build_hybrid_remainder_spectrum(X[ii,,drop=FALSE],C[ii,,drop=FALSE],k,rank,den,d$eid[ii],training_folds,privatecache,code,shared)
 fit<-fit_hybrid_topK_fixed_remainder_unbounded(Y[ii,,drop=FALSE],X[ii,,drop=FALSE],C[ii,,drop=FALSE],k,den,PREDICTION_BIVARIATE_MAXIT,rank,bundle)
 stopifnot(all(is.finite(fit$beta_incident)))
 z<-list(beta=fit$beta_incident,training_folds=sort(training_folds),k=k,n_train=length(ii),nll=fit$random_fit$fit$nll)
 tmp<-paste0(file,'.tmp');saveRDS(z,tmp,compress=FALSE);stopifnot(file.rename(tmp,file))
 # Only this run's rebuildable spectra are removed; retain compact coefficients.
 # Retain private spectra in the current rerun; any later cleanup needs a separate review.
 message('Cached ',code,' ',key,' k=',k);z
}
inner_for_outer<-function(f){
 file<-file.path(out,paste0('calibration_outer_',f,'.rds'));if(file.exists(file))return(readRDS(file))
 tr<-which(fold!=f);z<-matrix(NA_real_,N,2,dimnames=list(NULL,c('BLUP','HYBRID')));choices<-list()
 for(g in setdiff(allfolds,f)){
  trainfolds<-setdiff(allfolds,c(f,g));ii<-which(fold%in%trainfolds);va<-which(fold==g)
  stopifnot(!any(fold[ii]%in%c(f,g)))
  # Select K with one further CV level, restricted to these three folds.
  pp<-matrix(NA_real_,N,length(grid))
  for(h in trainfolds){tt<-setdiff(trainfolds,h);vv<-which(fold==h)
   for(jj in seq_along(grid)){bc<-getcoef(tt,grid[jj]);pp[vv,jj]<-drop(X[vv,,drop=FALSE]%*%bc$beta)}
  }
  acc<-vapply(seq_along(grid),function(jj)compute_partial_r2(y[ii],pp[ii,jj],C[ii,,drop=FALSE])$r2,0.)
  stopifnot(all(is.finite(acc)));kk<-grid[order(-acc,grid)[1]]
  b0<-getcoef(trainfolds,0L);bh<-if(kk==0L)b0 else getcoef(trainfolds,kk)
  z[va,'BLUP']<-drop(X[va,,drop=FALSE]%*%b0$beta);z[va,'HYBRID']<-drop(X[va,,drop=FALSE]%*%bh$beta)
  choices[[as.character(g)]]<-data.table(outer_fold=f,inner_validation_fold=g,training_folds=paste(trainfolds,collapse=';'),selected_k=kk,n_train=length(ii),n_validation=length(va))
 }
 stopifnot(all(is.finite(z[tr,,drop=FALSE])),all(is.na(z[fold==f,,drop=FALSE])))
 ans<-list(scores=z,choices=rbindlist(choices));saveRDS(ans,file,compress=FALSE);ans
}
