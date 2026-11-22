# Fit a disease-specific threshold model to four mutually exclusive timing
# categories, then derive observed-to-liability factors for each contrast.
# Estimate disease-specific threshold distances from the fixed-effect design
# and construct the liability conversion for each prospective interval.

fit_age_quadratic_threshold <- function(raw,C,age_center,linear_fit) {
  # Hold baseline non-age predictors fixed over follow-up. Standardization
  # here improves optimizer conditioning and leaves fitted thresholds unchanged.
  age <- C[,'AGE']
  X <- C[,setdiff(colnames(C),c('(Intercept)','AGE','AGE2')),drop=FALSE]
  X <- X[,apply(X,2,sd)>0,drop=FALSE]
  center <- colMeans(X)
  scale <- apply(X,2,sd)
  Xs <- sweep(sweep(X,2,center,'-'),2,scale,'/')
  t <- c(0,5,10)
  lo <- min(age)
  span <- max(age)+10-lo
  u <- outer(age-lo,t,'+')/span
  # Positive derivative at the youngest and oldest attained ages guarantees monotonicity.
  A <- span*(u-u^2/2)
  B <- span*u^2/2
  i <- seq_len(nrow(raw))
  category <- 4L-rowSums(raw)
  # The three thresholds give probabilities for four diagnosis categories.
  # The endpoint derivatives parameterize the monotone quadratic age term.
  fit_values <- function(par) {
    g <- exp(par[2:3])
    b <- par[1]-g[1]*A-g[2]*B-drop(Xs%*%par[-(1:3)])
    cdf <- cbind(1,pnorm(b),0)
    prob <- cdf[cbind(i,category)]-cdf[cbind(i,category+1L)]
    list(b=b,prob=prob,g=g)
  }
  # Differentiate the negative log likelihood with respect to the threshold,
  # log age derivatives and standardized non-age slopes.
  evaluate <- function(par, gradient=FALSE) {
    z <- fit_values(par)
    p <- pmax(z$prob,1e-300)
    if(!gradient) return(-sum(log(p)))
    d <- cbind(0,dnorm(z$b),0)
    hi <- cbind(i,category); low <- cbind(i,category+1L)
    db <- d[hi]-d[low]
    a <- cbind(0,A,0); b <- cbind(0,B,0)
    c(-sum(db/p),
      z$g[1]*sum((d[hi]*a[hi]-d[low]*a[low])/p),
      z$g[2]*sum((d[hi]*b[hi]-d[low]*b[low])/p),
      drop(crossprod(Xs,db/p)))
  }
  start <- c(linear_fit$T-linear_fit$gamma*lo,rep(log(linear_fit$gamma),2),rep(0,ncol(Xs)))
  fit <- optim(start,evaluate,function(par)evaluate(par,TRUE),method='L-BFGS-B',
               lower=c(-Inf,rep(log(1e-7),2),rep(-Inf,ncol(Xs))),
               upper=c(Inf,rep(log(2),2),rep(Inf,ncol(Xs))),
               control=list(maxit=2000L,factr=1e4))
  z <- fit_values(fit$par)
  stopifnot(fit$convergence==0L,all(z$prob>0),
            all(z$b[,1]>=z$b[,2]),all(z$b[,2]>=z$b[,3]))
  list(b=z$b, nll=fit$value, derivatives=z$g, age_center=age_center)
}
interval_factors <- function(raw,b) {
  # First compute the modeled interval probability K and its average
  # liability-shift derivative D. Use their ratio to scale variance.
  contrasts <- list(prevalent=c(0,1),early=c(1,2),late=c(2,3),full=c(1,3))
  do.call(rbind,lapply(names(contrasts),function(k){
    s <- contrasts[[k]][1]; e <- contrasts[[k]][2]
    y <- raw[,e]-if(s)raw[,s] else 0
    p <- mean(y)
    K <- mean(if(s)pnorm(b[,s])-pnorm(b[,e]) else pnorm(b[,e],lower.tail=FALSE))
    D <- mean(dnorm(b[,e])-if(s)dnorm(b[,s]) else 0)
    factor <- (K*(1-K)/(p*(1-p)*D))^2
    stopifnot(is.finite(factor),factor>0)
    data.frame(interval=k,p=p,K=K,D=D,factor=factor)
  }))
}
