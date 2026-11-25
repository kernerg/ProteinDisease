# Exact-trace adaptation of RHE-mc normal equations and SCORE cross-trait moments.
# All kernels and phenotypes live in the same fixed-effect residual space.
# T[a,b]=tr(K_a K_b); Q[a,tu]=Y_t' K_a Y_u; solve T theta_tu=Q_tu.
# No phenotype projection on another modality, PSD truncation, or ridge penalty.
rhe_qvec<-function(M)c(M[1,1],M[1,2],M[2,2])
rhe_solve<-function(G,Q){
 stopifnot(is.matrix(G),is.matrix(Q),nrow(G)==nrow(Q),ncol(Q)==3,all(is.finite(G)),all(is.finite(Q)))
 sc<-sqrt(diag(G));J<-G/outer(sc,sc);ev<-eigen(J,symmetric=TRUE,only.values=TRUE)$values
 if(min(ev)<=max(ev)*1e-12)stop('Moment equations numerically non-identifiable; no regularization or component imputation applied')
 est<-sweep(solve(J,sweep(Q,1,sc,'/')),1,sc,'/')
 sig<-setNames(lapply(seq_len(nrow(est)),function(i){v<-est[i,];matrix(c(v[1],v[2],v[2],v[3]),2)}),rownames(G))
 list(coefficients=est,Sigmas=sig,condition=max(ev)/min(ev),normalized_information_eigenvalues=ev,moment_residual=max(abs(G%*%est-Q)),G=G,Q=Q)
}
rhe_single<-function(lambda,Z,Ycross,n_eff,name='protein'){
 G<-matrix(c(sum(lambda^2),sum(lambda),sum(lambda),n_eff),2,2,dimnames=list(c(name,'residual'),c(name,'residual')))
 Q<-rbind(rhe_qvec(crossprod(Z,sweep(Z,1,lambda,'*'))),rhe_qvec(Ycross));rownames(Q)<-rownames(G);colnames(Q)<-c('11','12','22')
 rhe_solve(G,Q)
}
rhe_problem<-function(p){
 keys<-c(p$components,'residual');G<-matrix(0,length(keys),length(keys),dimnames=list(keys,keys));Q<-matrix(0,length(keys),3,dimnames=list(keys,c('11','12','22')))
 ix<-function(nm){z<-p$update_blocks[p$update_blocks$component==nm,];seq.int(z$start,z$end)}
 tr<-setNames(numeric(length(keys)),keys);tr[p$base]<-sum(p$lambda_base);tr['residual']<-p$n_eff
 Q[p$base,]<-rhe_qvec(crossprod(p$Z_base,sweep(p$Z_base,1,p$lambda_base,'*')));Q['residual',]<-rhe_qvec(p$Ycross)
 for(nm in setdiff(p$components,p$base)){j<-ix(nm);tr[nm]<-sum(diag(p$S)[j]);Q[nm,]<-rhe_qvec(crossprod(p$update_BY[j,,drop=FALSE]))}
 G['residual',]<-G[,'residual']<-tr;G[p$base,p$base]<-sum(p$lambda_base^2)
 for(nm in setdiff(p$components,p$base)){j<-ix(nm);G[p$base,nm]<-G[nm,p$base]<-sum(p$lambda_base*rowSums(p$A[,j,drop=FALSE]^2));for(mm in setdiff(p$components,p$base)){h<-ix(mm);G[nm,mm]<-sum(p$S[j,h,drop=FALSE]^2)}}
 rhe_solve(G,Q)
}
