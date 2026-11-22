# Research extension: supervised top-protein fixed effects + remainder BLUP.
# Source the current pipeline's lowrank_multivariate_reml.R,
# prediction_engine.R and bivariate_prediction_engine.R first.

rank_proteins_partial_r2 <- function(Y, X, C) {
  # Uses training outcomes only; ranks individual proteins, not PPCs.
  qrC <- qr(C)
  yr <- qr.resid(qrC, Y[,2]-Y[,1])
  Xr <- qr.resid(qrC, X)
  ss <- colSums(Xr^2)
  score <- as.numeric(crossprod(Xr,yr))^2 / (ss * sum(yr^2))
  score[!is.finite(score)] <- -Inf
  order(-score,seq_len(ncol(X)))
}

fit_top_protein_hybrid <- function(Y, X, C, k, denominator, maxit=500L,
                                   ranking=NULL) {
  stopifnot(nrow(Y)==nrow(X), nrow(C)==nrow(X), ncol(Y)==2L,
            k>=0L, k<ncol(X), all(is.finite(Y)), all(is.finite(X)),
            all(is.finite(C)))
  if(qr(C)$rank!=ncol(C)) stop('Ordinary covariates are rank deficient')
  if(is.null(ranking)) ranking <- rank_proteins_partial_r2(Y,X,C)
  selected <- if(k) ranking[seq_len(k)] else integer()
  remaining <- setdiff(seq_len(ncol(X)),selected)
  A <- cbind(C,X[,selected,drop=FALSE])
  if(qr(A)$rank!=ncol(A)) stop('Selected fixed-protein design is rank deficient')
  rr <- fit_bivariate_blup_fold(Y,X[,remaining,drop=FALSE],A,
                                denominator=denominator,maxit=maxit)
  # Henderson solution: recover fixed coefficients after accounting for the
  # remainder's posterior mean. Ordinary covariate effects are not part of
  # the evaluated protein score, but selected-protein fixed effects are.
  bf <- qr.coef(qr(A),Y-X[,remaining,drop=FALSE]%*%rr$beta_traits)
  beta <- matrix(0,ncol(X),2L)
  beta[remaining,] <- rr$beta_traits
  if(k) beta[selected,] <- bf[ncol(C)+seq_len(k),,drop=FALSE]
  if(any(!is.finite(beta))) stop('Nonfinite hybrid coefficients')
  list(beta_traits=beta, beta_incident=as.numeric(beta%*%c(-1,1)),
       selected=selected, fixed_coefficients=bf, reml=rr,
       ranking=ranking,k=k)
}

predict_top_protein_hybrid <- function(fit,X) as.numeric(X%*%fit$beta_incident)

select_hybrid_k <- function(Y,X,C,inner_fold,grid,denominator,maxit=500L) {
  grid <- sort(unique(as.integer(grid)))
  stopifnot(0L %in% grid,all(grid>=0),all(grid<ncol(X)))
  pred <- matrix(NA_real_,nrow(Y),length(grid))
  diagnostics <- list();ii <- 0L
  for(f in sort(unique(inner_fold))) {
    tr <- which(inner_fold!=f);va <- which(inner_fold==f)
    ranking <- rank_proteins_partial_r2(Y[tr,,drop=FALSE],X[tr,,drop=FALSE],C[tr,,drop=FALSE])
    for(j in seq_along(grid)) {
      z <- tryCatch(fit_top_protein_hybrid(Y[tr,,drop=FALSE],X[tr,,drop=FALSE],
             C[tr,,drop=FALSE],grid[j],denominator,maxit,ranking),error=function(e)e)
      good <- !inherits(z,'error')
      if(good) pred[va,j] <- predict_top_protein_hybrid(z,X[va,,drop=FALSE])
      ii<-ii+1L
      diagnostics[[ii]]<-data.frame(inner_fold=f,k=grid[j],fit_ok=good,
        error=if(good) '' else conditionMessage(z),
        nll=if(good) z$reml$fit$nll else NA_real_)
    }
  }
  r2<-vapply(seq_along(grid),function(j) {
    if(any(!is.finite(pred[,j])))return(NA_real_)
    compute_partial_r2(Y[,2]-Y[,1],pred[,j],C)$r2
  },numeric(1))
  if(!is.finite(r2[match(0,grid)])) stop('Vanilla BLUP failed inner validation')
  valid<-which(is.finite(r2))
  # Smaller k wins ties. Never select using outer held-out performance.
  chosen<-valid[order(-r2[valid],grid[valid])][1]
  list(k=grid[chosen],scores=data.frame(k=grid,inner_partial_R2=r2),
       diagnostics=do.call(rbind,diagnostics))
}

crossfit_top_protein_hybrid <- function(Y,X,C,fold,grid,denominator,maxit=500L,
                                       checkpoint=function(...)NULL) {
  stopifnot(length(unique(fold))>=3L)
  preds<-matrix(NA_real_,nrow(Y),2L,dimnames=list(NULL,c('vanilla','hybrid')))
  choices<-list();inner_scores<-list();inner_diagnostics<-list();coefficients<-list()
  for(f in sort(unique(fold))) {
    message('Outer fold ',f,': nested top-protein selection')
    tr<-which(fold!=f);te<-which(fold==f)
    # Remaining shared folds form inner folds: 4 inner folds with the
    # production five-fold map. No held-out outcome enters selection/ranking.
    sel<-select_hybrid_k(Y[tr,,drop=FALSE],X[tr,,drop=FALSE],C[tr,,drop=FALSE],
                        fold[tr],grid,denominator,maxit)
    rank<-rank_proteins_partial_r2(Y[tr,,drop=FALSE],X[tr,,drop=FALSE],C[tr,,drop=FALSE])
    base<-fit_top_protein_hybrid(Y[tr,,drop=FALSE],X[tr,,drop=FALSE],C[tr,,drop=FALSE],
                               0L,denominator,maxit,rank)
    hybrid<-if(sel$k==0L)base else fit_top_protein_hybrid(Y[tr,,drop=FALSE],
                   X[tr,,drop=FALSE],C[tr,,drop=FALSE],sel$k,denominator,maxit,rank)
    preds[te,'vanilla']<-predict_top_protein_hybrid(base,X[te,,drop=FALSE])
    preds[te,'hybrid']<-predict_top_protein_hybrid(hybrid,X[te,,drop=FALSE])
    choices[[as.character(f)]]<-data.frame(outer_fold=f,selected_k=sel$k,
                n_train=length(tr),n_test=length(te),n_cases_test=sum(Y[te,2]-Y[te,1]),
                selected_proteins=paste(colnames(X)[hybrid$selected],collapse=';'))
    sel$scores$outer_fold<-f;sel$diagnostics$outer_fold<-f
    inner_scores[[as.character(f)]]<-sel$scores
    inner_diagnostics[[as.character(f)]]<-sel$diagnostics
    coefficients[[as.character(f)]]<-list(vanilla=base$beta_traits,hybrid=hybrid$beta_traits)
    checkpoint(f,choices[[as.character(f)]],sel)
  }
  if(any(!is.finite(preds)))stop('Incomplete outer-fold predictions')
  list(predictions=preds,choices=do.call(rbind,choices),
       inner_scores=do.call(rbind,inner_scores),
       inner_diagnostics=do.call(rbind,inner_diagnostics),coefficients=coefficients)
}
