q3<-function(M)c(M[1,1],M[1,2],M[2,2])
solve_separable<-function(G,Q){sc<-sqrt(diag(G));J<-G/outer(sc,sc);ee<-eigen((J+t(J))/2,symmetric=TRUE,only.values=TRUE)$values;stopifnot(min(ee)>max(ee)*1e-12);v<-sweep(solve(J,sweep(Q,1,sc,'/')),1,sc,'/');list(SD=matrix(c(v[1,1],v[1,2],v[1,2],v[1,3]),2),SE=matrix(c(v[2,1],v[2,2],v[2,2],v[2,3]),2),condition=max(ee)/min(ee))}
# Exact two-trait information in the spectral basis of the fitted history kernel.
metric3<-function(a,b,c,w=1){matrix(c(sum(w*a*a),sum(w*2*a*b),sum(w*b*b),sum(w*2*a*b),sum(w*2*(a*c+b*b)),sum(w*2*b*c),sum(w*b*b),sum(w*2*b*c),sum(w*c*c)),3)}
make_history_weight<-function(lambda,n_eff,SD,E){
 Ei<-chol2inv(chol(E));aa<-E[1,1]+lambda*SD[1,1];bb<-E[1,2]+lambda*SD[1,2];cc<-E[2,2]+lambda*SD[2,2];dd<-aa*cc-bb^2;stopifnot(all(aa>0),all(dd>0));a<-cc/dd;b<- -bb/dd;c<-aa/dd
 A<-metric3(a,b,c,lambda^2);B<-metric3(a,b,c,lambda);C<-metric3(a,b,c)+metric3(Ei[1,1],Ei[1,2],Ei[2,2],n_eff-length(lambda));G<-rbind(cbind(A,B),cbind(B,C));list(G=G,a=a,b=b,c=c,Ei=Ei)
}
fit_history_weight<-function(w,lambda,Z,Ycross){
 x<-Z[,1]*w$a+Z[,2]*w$b;y<-Z[,1]*w$b+Z[,2]*w$c;perp<-Ycross-crossprod(Z);res<-crossprod(cbind(x,y))+w$Ei%*%perp%*%w$Ei
 q<-c(sum(lambda*x*x),2*sum(lambda*x*y),sum(lambda*y*y),res[1,1],2*res[1,2],res[2,2]);sc<-sqrt(diag(w$G));J<-w$G/outer(sc,sc);v<-solve(J,q/sc)/sc;ee<-eigen(J,symmetric=TRUE,only.values=TRUE)$values;list(SD=matrix(c(v[1],v[2],v[2],v[3]),2),SE=matrix(c(v[4],v[5],v[5],v[6]),2),condition=max(ee)/min(ee))
}
make_protein_weight<-function(lambda,H,lambdaP,n_eff,tau=.01){
 w<-1/(1+tau*lambdaP);delta<-w-1;w2m1<-w^2-1;S<-diag(length(lambda))+crossprod(H,H*delta);G<-matrix(c(sum(S^2*outer(lambda,lambda)),sum(lambda*(1+colSums(H^2*w2m1))),sum(lambda*(1+colSums(H^2*w2m1))),n_eff-length(lambdaP)+sum(w^2)),2);list(G=G,H=H,delta=delta,w2m1=w2m1)
}
fit_protein_weight<-function(w,lambda,Z,ZP,Ycross){
 B<-Z+crossprod(w$H,ZP*w$delta);Q<-rbind(q3(crossprod(B,B*lambda)),q3(Ycross+crossprod(ZP,ZP*w$w2m1)));solve_separable(w$G,Q)
}
fit_unweighted_history<-function(lambda,Z,Ycross,n_eff){G<-matrix(c(sum(lambda^2),sum(lambda),sum(lambda),n_eff),2);Q<-rbind(q3(crossprod(Z,Z*lambda)),q3(Ycross));solve_separable(G,Q)}
