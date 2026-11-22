# Expected Fisher information for exact single-kernel residual spectral REML.
# SEs condition on the supplied liability multiplier and frozen kernel geometry.
paper_spectral_pdv_inference <- function(Sigma_P,Sigma_E,lambda,n_perp,contrast,scale=1) {
  Sp<-as.matrix(Sigma_P); Se<-as.matrix(Sigma_E); m<-nrow(Sp)
  stopifnot(identical(dim(Sp),dim(Se)),length(contrast)==m,n_perp>=0)
  pairs<-which(lower.tri(Sp,diag=TRUE),arr.ind=TRUE)
  E<-lapply(seq_len(nrow(pairs)),function(j){B<-matrix(0,m,m);i<-pairs[j,1];k<-pairs[j,2];B[i,k]<-B[k,i]<-1;B})
  q<-length(E); info<-matrix(0,2*q,2*q)
  accumulate<-function(A,lam,weight){
    Ai<-solve(A); D<-c(lapply(E,function(B)lam*(Ai%*%B)),lapply(E,function(B)Ai%*%B))
    J<-matrix(0,2*q,2*q)
    for(a in seq_len(2*q))for(b in a:(2*q))J[a,b]<-J[b,a]<-.5*weight*sum(D[[a]]*t(D[[b]]))
    J
  }
  for(lam in as.numeric(lambda))info<-info+accumulate(Se+lam*Sp,lam,1)
  if(n_perp>0)info<-info+accumulate(Se,0,n_perp)
  ee<-eigen((info+t(info))/2,symmetric=TRUE);tol<-max(ee$values)*1e-10
  rank<-sum(ee$values>tol); n_eff<-length(lambda)+n_perp; kt<-sum(lambda)/n_eff
  c<-as.numeric(contrast); vp<-kt*drop(t(c)%*%Sp%*%c);ve<-drop(t(c)%*%Se%*%c);den<-vp+ve
  grad<-c(vapply(E,function(B)kt*drop(t(c)%*%B%*%c)*ve/den^2,0.0),vapply(E,function(B)-vp*drop(t(c)%*%B%*%c)/den^2,0.0))
  variance<-NA_real_;V<-matrix(NA_real_,2*q,2*q)
  if(rank==2*q&&is.finite(den)&&den>0){V<-ee$vectors%*%diag(1/ee$values)%*%t(ee$vectors);variance<-drop(t(grad)%*%V%*%grad)}
  dh<-if(exists("liability_variance_gradient",mode="function"))liability_variance_gradient(vp,ve,scale)else c(vp=scale*ve/den^2,ve=-scale*vp/den^2)
  grad_liability<-c(vapply(E,function(B)kt*drop(t(c)%*%B%*%c)*unname(dh["vp"]),0.0),vapply(E,function(B)drop(t(c)%*%B%*%c)*unname(dh["ve"]),0.0))
  var_liability<-if(all(is.finite(V)))drop(t(grad_liability)%*%V%*%grad_liability)else NA_real_
  estimate_liability<-if(exists("liability_variance_from_components",mode="function"))liability_variance_from_components(vp,ve,scale)else scale*vp/den
  list(estimate_observed=vp/den,se_observed=if(is.finite(variance)&&variance>=0)sqrt(variance)else NA_real_,
       estimate=estimate_liability,se=if(is.finite(var_liability)&&var_liability>=0)sqrt(var_liability)else NA_real_,gradient_liability=grad_liability,
       information=info,vcov=V,gradient_observed=grad,information_rank=rank,information_dimension=2*q,
       se_method='expected_Fisher_delta_conditional_on_liability_scale',
       se_status=if(rank!=2*q)'singular_information'else if(!is.finite(variance))'invalid_fraction'else 'ok')
}

# Re-express a contrast and its gradient using an already computed REML covariance.
paper_pdv_functional_from_vcov <- function(Sp,Se,kt,contrast,scale,V) {
 Sp<-as.matrix(Sp);Se<-as.matrix(Se);m<-nrow(Sp);cc<-as.numeric(contrast)
 pairs<-which(lower.tri(Sp,diag=TRUE),arr.ind=TRUE)
 E<-lapply(seq_len(nrow(pairs)),function(j){z<-matrix(0,m,m);i<-pairs[j,1];k<-pairs[j,2];z[i,k]<-z[k,i]<-1;z})
 vp<-kt*drop(t(cc)%*%Sp%*%cc);ve<-drop(t(cc)%*%Se%*%cc)
 dh<-liability_variance_gradient(vp,ve,scale)
 g<-c(vapply(E,function(z)kt*drop(t(cc)%*%z%*%cc)*unname(dh['vp']),0.),vapply(E,function(z)drop(t(cc)%*%z%*%cc)*unname(dh['ve']),0.))
 v<-drop(t(g)%*%V%*%g)
 list(estimate=liability_variance_from_components(vp,ve,scale),se=if(is.finite(v)&&v>=0)sqrt(v)else NA_real_,gradient=g)
}
