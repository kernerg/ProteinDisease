# The canonical six covariance parameters and optimizer are retained. This local
# namespace adds the ordinary-fixed-effect REML term in an existing SNP basis.
# It avoids recomputing a full GRM eigensystem for each disease-specific design.
snp_engine <- new.env(parent=.GlobalEnv)
for (name in c('lowrank_multivariate_reml.R','unbounded_lowrank_reml.R')) {
  sys.source(file.path(Sys.getenv('SNP_MODEL_ROOT',unset=file.path(Sys.getenv("CANONICAL_PAPER_ROOT"), "core/model")),name),snp_engine)
}
snp_engine$base_covariance_nll <- snp_engine$unbounded_reml_fullK_nll_from_covariances
snp_engine$unbounded_reml_validate_fullK_input <- function(input) {
  snp_engine$validate_multivariate_input(input)
  stopifnot(ncol(input$A_removed)==0L,input$n_perp==0L,ncol(input$Z)==2L)
  invisible(TRUE)
}
snp_engine$unbounded_reml_fullK_nll_from_covariances <- function(
    input,Sigma_P,Sigma_E,return_diagnostics=FALSE) {
  Q <- input$Q_fixed
  plain <- input
  plain$Q_fixed <- matrix(numeric(0),length(input$lambda),0)
  base <- snp_engine$base_covariance_nll(plain,Sigma_P,Sigma_E,return_diagnostics)
  value <- if (return_diagnostics) base$nll else base
  if (!is.finite(value) || !ncol(Q)) return(base)
  R <- chol(Sigma_E)
  W <- forwardsolve(t(R),diag(2))
  e <- eigen((W%*%Sigma_P%*%t(W)+W%*%t(Sigma_P)%*%t(W))/2,symmetric=TRUE)
  T <- t(W)%*%e$vectors
  inverse <- 1/(1+outer(input$lambda,e$values))
  d11 <- drop(inverse%*%(T[1,]^2))
  d12 <- drop(inverse%*%(T[1,]*T[2,]))
  d22 <- drop(inverse%*%(T[2,]^2))
  q <- ncol(Q)
  odd <- seq.int(1L,2L*q,by=2L)
  even <- odd+1L
  information <- matrix(0,2L*q,2L*q)
  information[odd,odd] <- crossprod(Q,Q*d11)
  information[odd,even] <- crossprod(Q,Q*d12)
  information[even,odd] <- t(information[odd,even,drop=FALSE])
  information[even,even] <- crossprod(Q,Q*d22)
  rhs <- numeric(2L*q)
  rhs[odd] <- crossprod(Q,d11*input$Z[,1]+d12*input$Z[,2])
  rhs[even] <- crossprod(Q,d12*input$Z[,1]+d22*input$Z[,2])
  ch <- tryCatch(chol(information),error=function(e)NULL)
  if (is.null(ch)) {
    if (return_diagnostics) {base$nll <- Inf;return(base)}
    return(Inf)
  }
  value <- value+sum(log(diag(ch)))-sum(forwardsolve(t(ch),rhs)^2)/2-q*log(2*pi)
  if (return_diagnostics) {base$nll <- value;return(base)}
  value
}
