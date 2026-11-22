# Frequency-weighted least squares equals refitting on duplicated bootstrap rows.
# An orthonormal basis for the original covariate space stabilizes normal equations.
prepare_frequency_metrics<-function(Y,BLUP,CZ,C){
 r<-qr(C)$rank;U<-qr.Q(qr(C))[,seq_len(r),drop=FALSE]
 K<-ncol(Y);ok<-which(colSums(is.finite(CZ))==nrow(CZ))
 S<-cbind(BLUP,CZ[,ok,drop=FALSE]);pair<-c(seq_len(K),ok)
 Z<-cbind(Y,S);nz<-ncol(Z);ns<-ncol(S);N<-nrow(Y)
 L<-r*r+r*nz+K+ns+ns
 H<-matrix(0,N,L);at<-0L
 take<-function(n){ix<-at+seq_len(n);at<<-at+n;ix}
 ig<-take(r*r)
 for(b in seq_len(r))for(a in seq_len(r))H[,ig[(b-1L)*r+a]]<-U[,a]*U[,b]
 ip<-take(r*nz)
 for(a in seq_len(r))H[,ip[(a-1L)*nz+seq_len(nz)]]<-Z*U[,a]
 iy<-take(K);H[,iy]<-Y
 iss<-take(ns);H[,iss]<-S*S
 iys<-take(ns);H[,iys]<-Y[,pair,drop=FALSE]*S
 list(H=H,ig=ig,ip=ip,iy=iy,iss=iss,iys=iys,r=r,K=K,nz=nz,ns=ns,pair=pair,CZ_columns=ok,codes=colnames(Y))
}
frequency_metrics<-function(p,w){
 N<-sum(w);h<-as.numeric(crossprod(w,p$H));G<-matrix(h[p$ig],p$r,p$r)
 P<-t(matrix(h[p$ip],p$nz,p$r))
 ee<-eigen(G,symmetric=TRUE);keep<-ee$values>max(ee$values)*1e-10
 if(!any(keep))stop('No estimable bootstrap covariate space')
 inv<-tcrossprod(sweep(ee$vectors[,keep,drop=FALSE],2,sqrt(ee$values[keep]),'/'))
 fitted<-inv%*%P;yp<-seq_len(p$K);sp<-p$K+seq_len(p$ns)
 cases<-h[p$iy];fraction<-cases/N
 vy<-cases-colSums(P[,yp,drop=FALSE]*fitted[,yp,drop=FALSE])
 vs<-h[p$iss]-colSums(P[,sp,drop=FALSE]*fitted[,sp,drop=FALSE])
 cv<-h[p$iys]-colSums(P[,p$pair,drop=FALSE]*fitted[,sp,drop=FALSE])
 vy[cases<=0|cases>=N|vy<=0]<-NA_real_;vs[vs<=0]<-NA_real_
 rr<-cv/sqrt(vy[p$pair]*vs);rr[!is.finite(rr)]<-NA_real_
 R<-matrix(NA_real_,p$K,2,dimnames=list(p$codes,c('BLUP_FE','CZ')))
 R[,1]<-rr[seq_len(p$K)];R[p$CZ_columns,2]<-rr[p$K+seq_along(p$CZ_columns)]
 list(r=R,r2=R*R,adjustment=(vy/N)/(fraction*(1-fraction)),n_cases=cases,n_controls=N-cases)
}

original_prepare_frequency_metrics<-prepare_frequency_metrics
original_frequency_metrics<-frequency_metrics
prepare_frequency_metrics<-function(Y,BLUP,CZ,C){
 if(!is.list(C))return(original_prepare_frequency_metrics(Y,BLUP,CZ,C))
 list(by_disease=lapply(seq_len(ncol(Y)),function(i)original_prepare_frequency_metrics(Y[,i,drop=FALSE],BLUP[,i,drop=FALSE],CZ[,i,drop=FALSE],C[[colnames(Y)[i]]])),codes=colnames(Y))
}
frequency_metrics<-function(p,w){
 if(is.null(p$by_disease))return(original_frequency_metrics(p,w))
 z<-lapply(p$by_disease,function(x)original_frequency_metrics(x,w));R<-do.call(rbind,lapply(z,function(a)a$r));rownames(R)<-p$codes
 list(r=R,r2=R^2,adjustment=setNames(vapply(z,function(a)a$adjustment,numeric(1)),p$codes),n_cases=setNames(vapply(z,function(a)a$n_cases,numeric(1)),p$codes),n_controls=setNames(vapply(z,function(a)a$n_controls,numeric(1)),p$codes))
}
