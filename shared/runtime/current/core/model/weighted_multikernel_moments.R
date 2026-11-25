# Exact covariance-moment estimator in the SNP spectral coordinate system.
# W=(I+tau K_protein)^-1, fixed before fitting outcomes. All components unbounded.
fast4_geometry<-function(A,lambdaG,lambdaP,blocks,tau=.01){
 ix<-function(nm){b<-blocks[blocks$component==nm,];seq.int(b$start,b$end)}
 p<-ix('protein');stopifnot(length(p)==length(lambdaP),nrow(A)==length(lambdaG),all(lambdaP>0),all(lambdaG>0))
 B<-sweep(A[,p,drop=FALSE],2,sqrt(lambdaP),'/');delta<-1/(1+tau*lambdaP)-1
 C<-crossprod(B,A);WA<-A+B%*%sweep(C,1,delta,'*');SW<-crossprod(A,WA)
 LB<-sweep(B,1,lambdaG,'*');GUU<-crossprod(B,LB)
 tgg<-sum(lambdaG^2)+2*sum(delta*colSums(LB^2))+sum(GUU^2*outer(delta,delta));rm(LB,GUU)
 list(A=A,WA=WA,SW=SW,B=B,lambdaG=lambdaG,lambdaP=lambdaP,delta=delta,blocks=blocks,tau=tau,
      gG=colSums(sweep(WA^2,1,lambdaG,'*')),gE=colSums(WA^2),tgg=tgg,
      tge=sum(lambdaG)+sum(((1+delta)^2-1)*colSums(sweep(B^2,1,lambdaG,'*'))),
      tee=length(lambdaG)-length(lambdaP)+sum((1+delta)^2))
}
fast4_design<-function(o,history_columns,history_scale){
 ix<-function(nm){b<-o$blocks[o$blocks$component==nm,];seq.int(b$start,b$end)}
 sets<-list(protein=ix('protein'),metabolomics=ix('metabolomics'),icd=ix('icd')[history_columns]);s<-c(protein=1,metabolomics=1,icd=history_scale)
 keys<-c('protein','snp','icd','metabolomics','residual');G<-matrix(0,5,5,dimnames=list(keys,keys));G['snp','snp']<-o$tgg;G['snp','residual']<-G['residual','snp']<-o$tge;G['residual','residual']<-o$tee
 for(n in names(sets)){j<-sets[[n]];G[n,'snp']<-G['snp',n]<-sum(o$gG[j])*s[n]^2;G[n,'residual']<-G['residual',n]<-sum(o$gE[j])*s[n]^2
  for(m in names(sets)){k<-sets[[m]];G[n,m]<-sum(o$SW[j,k,drop=FALSE]^2)*s[n]^2*s[m]^2}}
 list(G=G,sets=sets,scale=s)
}
fast4_moments<-function(o,design,Zg,Ycross){
 Zp<-crossprod(o$B,Zg);WY<-Zg+o$B%*%sweep(Zp,1,o$delta,'*');BY<-crossprod(o$WA,Zg)
 Q<-matrix(0,5,3,dimnames=list(rownames(design$G),c('11','12','22')))
 Q['snp',]<-rhe_qvec(crossprod(WY,sweep(WY,1,o$lambdaG,'*')));Q['residual',]<-rhe_qvec(crossprod(WY))
 stopifnot(max(abs(crossprod(Zg)-Ycross))<1e-5)
 for(n in names(design$sets)){j<-design$sets[[n]];Q[n,]<-rhe_qvec(crossprod(BY[j,,drop=FALSE]))*design$scale[n]^2}
 list(G=design$G,Q=Q)
}
fast4_specs<-function()list(protein='protein',snp='snp',icd='icd',metabolomics='metabolomics',protein_snp=c('protein','snp'),protein_icd=c('protein','icd'),protein_metabolomics=c('protein','metabolomics'),full=c('protein','snp','icd','metabolomics'))
fast4_fit_all<-function(m){lapply(fast4_specs(),function(n){k<-c(n,'residual');rhe_solve(m$G[k,k,drop=FALSE],m$Q[k,,drop=FALSE])})}
