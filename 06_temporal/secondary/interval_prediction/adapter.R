# Extends the canonical prediction adapter to three cumulative phenotypes.
# The likelihood/optimizer remain the package's canonical trivariate REML.
tri_target <- function(Y) {
 if(identical(TARGET_WINDOW,'early'))as.numeric(Y[,'C5']-Y[,'C0']) else as.numeric(Y[,'C10']-Y[,'C5'])
}
rank_proteins_training_partial_R2 <- function(Y_C0_C10,X,C){
 q<-qr(C);yr<-qr.resid(q,tri_target(Y_C0_C10));xr<-qr.resid(q,X)
 v<-as.numeric(crossprod(xr,yr))^2/(colSums(xr^2)*sum(yr^2));v[!is.finite(v)]<--Inf;order(-v,seq_len(ncol(X)))
}
tri_feature_fit <- function(Y,X,C,spec,maxit){
 stopifnot(identical(colnames(Y),c('C0','C5','C10')),nrow(Y)==nrow(X),nrow(X)==nrow(C),nrow(spec$V)==ncol(X))
 q<-qr(C);stopifnot(q$rank==ncol(C));yr<-qr.resid(q,Y);xr<-qr.resid(q,X)
 Z<-sweep(crossprod(spec$V,crossprod(xr,yr)),1,spec$s,'/');colnames(Z)<-colnames(Y)
 ne<-nrow(Y)-q$rank;np<-ne-length(spec$lambda);stopifnot(np>=0)
 inp<-list(Z=Z,Yperp=.bu_blup_symm(crossprod(yr)-crossprod(Z)),lambda=as.numeric(spec$lambda),n_perp=as.integer(np),A_removed=matrix(numeric(0),length(spec$lambda),0),Q_fixed=matrix(numeric(0),length(spec$lambda),0),metadata=list(n=nrow(Y),n_eff=ne,model_type='trivariate',traits=colnames(Y),contrasts=list(early=c(-1,1,0),late=c(0,-1,1)),kernel_trace_remainder=sum(spec$lambda)/ne))
 z<-fit_trivariate_unbounded_lowrank_reml(inp,maxit=maxit);f<-z$fit;stopifnot(isTRUE(f$fit_ok),identical(colnames(z$input_interval$Z),c('D0_5','D5_10','C0')))
 Q<-matrix(0,length(spec$lambda),3)
 for(j in seq_along(spec$lambda))Q[j,]<-as.numeric(f$Sigma_P%*%solve(f$Sigma_E+spec$lambda[j]*f$Sigma_P,z$input_interval$Z[j,]))
 bi<-spec$V%*%sweep(Q,1,spec$s,'*')/spec$denominator;colnames(bi)<-c('D0_5','D5_10','C0');bc<-bi%*%solve(z$basis$T);colnames(bc)<-colnames(Y)
 list(beta_cumulative=bc,beta_interval=bi,fit=f,psd_fit=z$psd_fit,roundtrip=z$fitted_roundtrip,kernel_trace=sum(spec$lambda)/ne)
}
fit_hybrid_topK_fixed_remainder_unbounded <- function(Y_C0_C10,X,C,k,denominator,maxit=4000L,ranking=NULL,spectrum_bundle=NULL){
 Y<-as.matrix(Y_C0_C10);if(is.null(ranking))ranking<-rank_proteins_training_partial_R2(Y,X,C)
 des<-hybrid_topK_design(X,C,k,ranking);A<-des$A;rem<-des$remaining;sel<-des$selected
 sp<-if(is.null(spectrum_bundle))bivariate_unbounded_feature_spectrum(X[,rem,drop=FALSE],qr(A),denominator)else if(!is.null(spectrum_bundle$spectrum))spectrum_bundle$spectrum else spectrum_bundle
 rr<-tri_feature_fit(Y,X[,rem,drop=FALSE],A,sp,maxit)
 bf<-qr.coef(qr(A),Y-X[,rem,drop=FALSE]%*%rr$beta_cumulative)
 bc<-matrix(0,ncol(X),3,dimnames=list(colnames(X),colnames(Y)));bc[rem,]<-rr$beta_cumulative;if(k)bc[sel,]<-bf[ncol(C)+seq_len(k),,drop=FALSE]
 b<-if(TARGET_WINDOW=='early')bc[,'C5']-bc[,'C0']else bc[,'C10']-bc[,'C5'];stopifnot(all(is.finite(b)))
 list(beta_cumulative=bc,beta_incident=as.numeric(b),selected_names=colnames(X)[sel],random_fit=rr,k=k,spectrum_source=if(is.null(spectrum_bundle))'inline'else spectrum_bundle$source,spectrum_file=if(is.null(spectrum_bundle))NA_character_ else spectrum_bundle$cache_file)
}

# Original nested validation algorithm with the target contrast changed.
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
  y<-tri_target(Y)
  r2<-vapply(seq_along(grid),function(j)if(any(!is.finite(pred[,j])))NA_real_ else partial_r2_fun(y,pred[,j],C)$r2,numeric(1))
  if(!is.finite(r2[match(0L,grid)]))stop("Full-proteome unbounded REML failed inner validation")
  valid<-which(is.finite(r2));chosen<-valid[order(-r2[valid],grid[valid])][1]
  list(k=grid[chosen],scores=data.frame(k=grid,inner_partial_R2=r2),diagnostics=do.call(rbind,diagnostics))
}
