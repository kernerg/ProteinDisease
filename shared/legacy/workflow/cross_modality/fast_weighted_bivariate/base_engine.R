# Matrix-free bivariate covariance moments. Kernels and weights act in the
# same ordinary-covariate + metabolomic-PC residual space.
project_joint<-function(g,X)X-g$Qall%*%crossprod(g$Qall,X)
psd_root<-function(S){e<-eigen((S+t(S))/2,symmetric=TRUE);stopifnot(min(e$values)>-1e-8);ii<-which(e$values>max(1,max(e$values))*1e-12);if(!length(ii))return(matrix(0,2,0));sweep(e$vectors[,ii,drop=FALSE],2,sqrt(e$values[ii]),'*')}
vp_apply<-function(g,w,X1,X2){
 Z1<-crossprod(g$UP,X1);Z2<-crossprod(g$UP,X2)
 list(X1*w$Ei[1,1]+X2*w$Ei[1,2]+g$UP%*%(Z1*w$d11+Z2*w$d12),X1*w$Ei[1,2]+X2*w$Ei[2,2]+g$UP%*%(Z1*w$d12+Z2*w$d22))
}
make_joint_weight<-function(g,SP,SD,E){
 Ei<-chol2inv(chol(E));l<-g$lambdaP;aa<-E[1,1]+l*SP[1,1];bb<-E[1,2]+l*SP[1,2];cc<-E[2,2]+l*SP[2,2];de<-aa*cc-bb^2;stopifnot(all(aa>0),all(de>0))
 w<-list(SP=SP,SD=SD,E=E,Ei=Ei,d11=cc/de-Ei[1,1],d12=-bb/de-Ei[1,2],d22=aa/de-Ei[2,2],Z1=matrix(0,g$N,0),Z2=matrix(0,g$N,0),Hinv=matrix(0,0,0))
 LD<-psd_root(SD);qd<-ncol(LD)
 if(qd){j<-rep(seq_len(ncol(g$FD)),each=qd);B1<-sweep(g$FD[,j,drop=FALSE],2,rep(LD[1,],ncol(g$FD)),'*');B2<-sweep(g$FD[,j,drop=FALSE],2,rep(LD[2,],ncol(g$FD)),'*');V<-vp_apply(g,w,B1,B2);H<-diag(ncol(B1))+crossprod(B1,V[[1]])+crossprod(B2,V[[2]]);w$Hinv<-chol2inv(chol((H+t(H))/2));w$Z1<-V[[1]];w$Z2<-V[[2]]}
 w
}
weight_apply<-function(g,w,X1,X2){
 X1<-project_joint(g,X1);X2<-project_joint(g,X2);out<-vp_apply(g,w,X1,X2)
 if(ncol(w$Z1)){a<-w$Hinv%*%(crossprod(w$Z1,X1)+crossprod(w$Z2,X2));out[[1]]<-out[[1]]-w$Z1%*%a;out[[2]]<-out[[2]]-w$Z2%*%a}
 out
}
kernel_apply<-function(g,X){
 R<-project_joint(g,X);list(protein=g$UP%*%(g$lambdaP*crossprod(g$UP,R)),snp=g$KG%*%R-g$centerG*R,icd=g$FD%*%crossprod(g$FD,R),residual=R)
}
# Centering the SNP kernel against residual identity improves numerical
# conditioning. It is an invertible parameterization; residual is recovered.
parameter_map<-function()data.frame(component=rep(c('protein','snp','icd','residual'),each=3),entry=rep(c('11','12','22'),4),stringsAsFactors=FALSE)
derivative_actions<-function(g,X1,X2){
 a<-kernel_apply(g,X1);b<-kernel_apply(g,X2);zero<-matrix(0,nrow(X1),ncol(X1));out<-list()
 for(nm in names(a)){out[[paste0(nm,'_11')]]<-list(a[[nm]],zero);out[[paste0(nm,'_12')]]<-list(b[[nm]],a[[nm]]);out[[paste0(nm,'_22')]]<-list(zero,b[[nm]])};out
}
# One trace block: u has covariance W. E[(C_a u)'W(C_b u)] gives
# tr(W C_a W C_b). The finite-probe Gram matrix remains symmetric PSD.
trace_block<-function(g,w,U1,U2){
 acts<-derivative_actions(g,U1,U2);A1<-do.call(cbind,lapply(acts,`[[`,1));A2<-do.call(cbind,lapply(acts,`[[`,2));WA<-weight_apply(g,w,A1,A2);s<-ncol(U1);G<-matrix(0,12,12)
 for(a in 1:12){ia<-seq.int((a-1)*s+1,a*s);for(b in a:12){ib<-seq.int((b-1)*s+1,b*s);v<-sum(A1[,ia,drop=FALSE]*WA[[1]][,ib,drop=FALSE])+sum(A2[,ia,drop=FALSE]*WA[[2]][,ib,drop=FALSE]);G[a,b]<-G[b,a]<-v}}
 G
}
sample_working<-function(g,w,s){
 # Draw all three sources even for zero components to share random numbers.
 E0<-matrix(rnorm(g$N*2*s),g$N,2*s);P0<-matrix(rnorm(ncol(g$UP)*2*s),ncol(g$UP),2*s);D0<-matrix(rnorm(ncol(g$FD)*2*s),ncol(g$FD),2*s)
 add<-function(Z,S,F=NULL,l=NULL){L<-psd_root(S);if(!ncol(L))return(list(matrix(0,g$N,s),matrix(0,g$N,s)));a<-Z[,seq_len(s),drop=FALSE];b<-Z[,s+seq_len(s),drop=FALSE];if(!is.null(l)){a<-a*sqrt(l);b<-b*sqrt(l)};if(!is.null(F)){a<-F%*%a;b<-F%*%b};list(a*L[1,1]+if(ncol(L)>1)b*L[1,2]else 0,a*L[2,1]+if(ncol(L)>1)b*L[2,2]else 0)}
 e<-add(E0,w$E);p<-add(P0,w$SP,g$UP,g$lambdaP);d<-add(D0,w$SD,g$FD)
 weight_apply(g,w,e[[1]]+p[[1]]+d[[1]],e[[2]]+p[[2]]+d[[2]])
}
build_traces<-function(g,w,nprobe=1024L,batch=16L,seed=202610300L){
 set.seed(seed);G<-matrix(0,12,12);half<-NULL
 for(j in seq_len(nprobe%/%batch)){u<-sample_working(g,w,batch);G<-G+trace_block(g,w,u[[1]],u[[2]]);if(j*batch==nprobe/2)half<-G/(nprobe/2);if(j%%8==0){cat('TRACE ',j*batch,'/',nprobe,'\n');flush.console()}}
 list(G=G/nprobe,G_half=half,nprobe=nprobe)
}
weighted_binary_fit<-function(g,w,tr,Y){
 wy<-weight_apply(g,w,Y[,1,drop=FALSE],Y[,2,drop=FALSE]);a<-kernel_apply(g,wy[[1]]);b<-kernel_apply(g,wy[[2]]);q<-unlist(lapply(names(a),function(nm)c(sum(wy[[1]]*a[[nm]]),sum(wy[[1]]*b[[nm]])+sum(wy[[2]]*a[[nm]]),sum(wy[[2]]*b[[nm]]))))
 solve_one<-function(G){sc<-sqrt(diag(G));J<-G/outer(sc,sc);ev<-eigen((J+t(J))/2,symmetric=TRUE,only.values=TRUE)$values;stopifnot(min(ev)>max(ev)*1e-12);v<-solve(J,q/sc)/sc;S<-setNames(lapply(1:4,function(i){z<-v[(i-1)*3+1:3];matrix(c(z[1],z[2],z[2],z[3]),2)}),c('protein','snp','icd','residual'));S$residual<-S$residual-g$centerG*S$snp;list(Sigmas=S,condition=max(ev)/min(ev),equation_residual=max(abs(G%*%v-q)))}
 list(main=solve_one(tr$G),half=solve_one(tr$G_half),q=q)
}
