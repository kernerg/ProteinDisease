# Feasible GLS / Fisher-scoring using the same exact spectral moment equations.
# Weights adapt to each outcome; no cross-disease covariance reference is used.
spectral_nll<-function(lambda,Z,Ycross,ne,S,E){
 a<-E[1,1]+lambda*S[1,1];b<-E[1,2]+lambda*S[1,2];c<-E[2,2]+lambda*S[2,2];de<-a*c-b*b;dd<-det(E)
 if(E[1,1]<=0||dd<=0||any(a<=0)||any(de<=0))return(Inf)
 R<-Ycross-crossprod(Z);.5*(sum(log(de)+(c*Z[,1]^2-2*b*Z[,1]*Z[,2]+a*Z[,2]^2)/de)+(ne-length(lambda))*log(dd)+sum(solve(E)*R))
}
adaptive_single<-function(lambda,Z,Ycross,ne,maxit=60L){
 V<-Ycross/ne;S<-.01*V;E<-V;val<-spectral_nll(lambda,Z,Ycross,ne,S,E);stopifnot(is.finite(val));converged<-FALSE;last<-NULL
 for(it in seq_len(maxit)){
  fit<-tryCatch(fit_history_weight(make_history_weight(lambda,ne,S,E),lambda,Z,Ycross),error=function(e)NULL);if(is.null(fit))break;project<-function(A){e<-eigen((A+t(A))/2,symmetric=TRUE);sweep(e$vectors,2,pmax(e$values,0),'*')%*%t(e$vectors)};stepS<-project(fit$SD)-S;stepE<-fit$SE-E;alpha<-1
  repeat{ns<-S+alpha*stepS;ee<-E+alpha*stepE;nv<-spectral_nll(lambda,Z,Ycross,ne,ns,ee);valid_info<-FALSE;if(is.finite(nv)){valid_info<-tryCatch({GG<-make_history_weight(lambda,ne,ns,ee)$G;dd<-sqrt(diag(GG));ev<-eigen(GG/outer(dd,dd),symmetric=TRUE,only.values=TRUE)$values;min(ev)>max(ev)*1e-10},error=function(e)FALSE)};if(valid_info&&nv<=val+1e-8)break;alpha<-alpha/2;if(alpha<2^-25)break}
  if(alpha<2^-25){last<-fit;break}
  change<-max(abs(c(ns-S,ee-E)))/max(1e-10,max(abs(c(S,E))));improve<-val-nv;S<-ns;E<-ee;val<-nv;last<-fit
  if(change<1e-7 || (improve>=0&&improve<1e-10*(1+abs(val)))){converged<-TRUE;break}
 }
 list(SD=S,SE=E,nll=val,iterations=it,converged=converged,condition=if(is.null(last))NA_real_ else last$condition)
}
