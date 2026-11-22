suppressPackageStartupMessages(library(data.table))
source('snp/fixed_effect_engine.R')
set.seed(1107)
n <- 48L
q <- 3L
A <- matrix(rnorm(n*n),n,n)
K <- crossprod(A)/n+diag(.2,n)
e <- eigen(K,symmetric=TRUE)
Y <- matrix(rnorm(n*2),n,2)
C <- matrix(rnorm(n*q),n,q)
Q <- qr.Q(qr(C))
R <- qr.Q(qr(C),complete=TRUE)[,seq.int(q+1L,n),drop=FALSE]
re <- eigen(crossprod(R,K%*%R),symmetric=TRUE)
x <- list(lambda=e$values,Z=crossprod(e$vectors,Y),Yperp=matrix(0,2,2),
          n_perp=0L,A_removed=matrix(numeric(0),n,0),Q_fixed=crossprod(e$vectors,Q))
y <- list(lambda=re$values,Z=crossprod(re$vectors,crossprod(R,Y)),Yperp=matrix(0,2,2),
          n_perp=0L,A_removed=matrix(numeric(0),n-q,0),Q_fixed=matrix(numeric(0),n-q,0))
errors <- numeric()
for (sg in list(matrix(c(.2,.04,.04,.1),2),matrix(c(-.01,.02,.02,.03),2),matrix(0,2,2))) {
  se <- matrix(c(1,.1,.1,.8),2)
  lhs <- snp_engine$unbounded_reml_fullK_nll_from_covariances(x,sg,se)
  rhs <- snp_engine$base_covariance_nll(y,sg,se)
  errors <- c(errors,lhs-rhs)
}
stopifnot(max(abs(errors))<1e-8)
cat('Explicit kernel projection agrees with fixed-effect spectral likelihood; max error',max(abs(errors)),'\n')
