# Exact two-trait P+G moment equations for an arbitrary frozen bivariate
# protein/residual working covariance, in the SNP spectral residual basis.
pg_geometry<-function(o,SP,E){
 l<-o$lambdaP;Ei<-solve(E);a<-E[1,1]+l*SP[1,1];b<-E[1,2]+l*SP[1,2];c<-E[2,2]+l*SP[2,2];de<-a*c-b*b;stopifnot(all(de>0));D<-cbind(c/de-Ei[1,1],-b/de-Ei[1,2],a/de-Ei[2,2]);ev<-c(Ei[1,1],Ei[1,2],Ei[2,2]);dg<-diag(o$Guu);dgg<-o$diagG2
 T<-list(matrix(c(1,0,0,0),2),matrix(c(0,1,1,0),2),matrix(c(0,0,0,1),2));map<-matrix(c(1,2,2,3),2);keys<-c('protein','snp','residual');G<-matrix(0,9,9)
 for(ka in 1:3)for(kb in ka:3){
  key<-paste0(ka,kb)
  v<-switch(key,'11'=l*l,'12'=l*dg,'13'=l,'22'=dgg,'23'=dg,'33'=rep(1,length(l)))
  tr0<-switch(key,'11'=sum(l*l),'12'=sum(l*dg),'13'=sum(l),'22'=sum(o$lambdaG^2),'23'=sum(o$lambdaG),'33'=o$n_eff)
  HD<-if(key=='22')crossprod(D,(o$Guu^2)%*%D)else crossprod(D,D*v)
  di<-drop(crossprod(D,v));S<-outer(ev,ev)*tr0+outer(ev,di)+outer(di,ev)+HD
  for(ta in 1:3)for(tb in 1:3){z<-0;for(i in 1:2)for(j in 1:2)for(k in 1:2)for(h in 1:2)z<-z+T[[ta]][j,k]*T[[tb]][h,i]*S[map[i,j],map[k,h]];G[(ka-1)*3+ta,(kb-1)*3+tb]<-z;G[(kb-1)*3+tb,(ka-1)*3+ta]<-z}
 }
 sc<-sqrt(diag(G));J<-G/outer(sc,sc);ee<-eigen(J,symmetric=TRUE,only.values=TRUE)$values;stopifnot(min(ee)>max(ee)*1e-12)
 list(G=G,D=D,Ei=Ei,B=o$B,lambdaP=l,lambdaG=o$lambdaG,condition=max(ee)/min(ee),SP=SP,E=E)
}
pg_fit<-function(w,Y,Zp=NULL){
 if(is.null(Zp))Zp<-crossprod(w$B,Y)
 WY<-Y%*%w$Ei+w$B%*%cbind(Zp[,1]*w$D[,1]+Zp[,2]*w$D[,2],Zp[,1]*w$D[,2]+Zp[,2]*w$D[,3]);Z<-Zp%*%w$Ei+cbind(Zp[,1]*w$D[,1]+Zp[,2]*w$D[,2],Zp[,1]*w$D[,2]+Zp[,2]*w$D[,3])
 q3s<-function(A)c(A[1,1],2*A[1,2],A[2,2]);q<-c(q3s(crossprod(Z,Z*w$lambdaP)),q3s(crossprod(WY,WY*w$lambdaG)),q3s(crossprod(WY)))
 sc<-sqrt(diag(w$G));v<-solve(w$G/outer(sc,sc),q/sc)/sc;S<-setNames(lapply(1:3,function(i){z<-v[(i-1)*3+1:3];matrix(c(z[1],z[2],z[2],z[3]),2)}),c('protein','snp','residual'));list(Sigmas=S,condition=w$condition,q=q)
}
