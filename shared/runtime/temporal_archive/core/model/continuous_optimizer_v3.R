# Exact likelihood gradients and parameter scaling for continuous-time REML.
ctd_score <- function(suff,Se,Om,B) {
  R<-chol(Se);W<-forwardsolve(t(R),diag(nrow(Se)))
  ee<-eigen(ctd_symm(W%*%(B%*%Om%*%t(B))%*%t(W)),symmetric=TRUE)
  a<-1+outer(suff$lambda,ee$values)
  if(any(a<=1e-10))stop('Invalid total covariance')
  T<-t(W)%*%ee$vectors;zt<-suff$Z%*%T
  u<-(zt/a)%*%t(T);Si<-chol2inv(R)
  Gse<-.5*(T%*%diag(colSums(1/a))%*%t(T)-crossprod(u)+suff$n_perp*Si-Si%*%suff$Yperp%*%Si)
  weighted<-sweep(1/a,1,suff$lambda,'*')
  Gom<-.5*crossprod(B,(T%*%diag(colSums(weighted))%*%t(T)-crossprod(u,sweep(u,1,suff$lambda,'*')))%*%B)
  L<-t(R);Gl<-2*Gse%*%L;g<-numeric(nrow(Se)*(nrow(Se)+1)/2);k<-1L
  for(i in seq_len(nrow(Se)))for(j in seq_len(i)){g[k]<-Gl[i,j]*if(i==j)L[i,j]else 1;k<-k+1L}
  list(component=c(Gom[1,1],2*Gom[1,2],Gom[2,2]),residual=g)
}
ctd_optimize_v2 <- function(st,nll,suff,B,n_component,lower,upper,maxit) {
  K<-ncol(suff$Z);q<-K*(K+1)/2
  component_scale<-max(abs(st[seq_len(n_component)]),median(diag(suff$S0))/max(mean(B[,1]^2),1e-8),1e-5)
  rs<-numeric(q);k<-1L
  for(i in seq_len(K))for(j in seq_len(i)){rs[k]<-if(i==j)1 else sqrt(max(suff$S0[i,i],suff$S0[j,j],1e-8));k<-k+1L}
  ps<-c(rep(component_scale,n_component),rs);st<-pmin(pmax(st,lower),upper)
  fn<-function(x){p<-x*ps;if(any(p<lower)||any(p>upper))return(1e100);nll(p)/suff$n_eff}
  gr<-function(x){p<-x*ps;Se<-unpack_covariance_K(p[n_component+seq_len(q)],K)
    Om<-if(n_component==1)matrix(c(p[1],0,0,0),2,2)else matrix(c(p[1],p[2],p[2],p[3]),2,2)
    s<-tryCatch(ctd_score(suff,Se,Om,B),error=function(e)NULL)
    if(is.null(s))return(rep(0,length(p)))
    c(if(n_component==1)s$component[1]else s$component,s$residual)*ps/suff$n_eff}
  lo<-lower/ps;hi<-upper/ps
  r<-optim(st/ps,fn,gr,method='BFGS',
           control=list(maxit=maxit,reltol=1e-13))
  g<-gr(r$par);g[r$par<=lo+1e-8 & g>0]<-0;g[r$par>=hi-1e-8 & g<0]<-0
  r$max_scaled_gradient<-max(abs(g));r$initial_nll<-nll(st)
  r$par<-r$par*ps;r$value<-nll(r$par)
  # A convergence code alone is insufficient when line search stalls.
  if(r$convergence==0 && (!is.finite(r$max_scaled_gradient)||r$max_scaled_gradient>1e-5))r$convergence<-10L
  message(sprintf("Optimizer v2: initial nll %.9f -> %.9f; scaled gradient %.3g; status %d",r$initial_nll,r$value,r$max_scaled_gradient,r$convergence))
  r
}
