suppressPackageStartupMessages(library(data.table))
primary_groups<-c('White_British_22006','Non_British_European','South_Asian','African')
compute_all_metrics<-function(Y,S,C){
 q<-qr(C);yr<-qr.resid(q,Y)
 good<-colSums(is.finite(S))==nrow(S)
 sr<-matrix(NA_real_,nrow(S),ncol(S),dimnames=dimnames(S))
 if(any(good))sr[,good]<-qr.resid(q,S[,good,drop=FALSE])
 vy<-colMeans(yr^2);vs<-colMeans(sr^2);cv<-colMeans(yr*sr)
 r<-cv/sqrt(vy*vs);r[!is.finite(r)]<-NA_real_
 p<-colMeans(Y);adj<-vy/(p*(1-p));adj[!is.finite(adj)]<-NA_real_
 list(r=r,r2=r*r,adjustment=adj,rank=q$rank,n_cases=colSums(Y),n_controls=nrow(Y)-colSums(Y))
}
weighted_mean_strict<-function(x,w){
 if(!length(x)||any(!is.finite(x))||any(!is.finite(w))||sum(w)<=0)NA_real_ else sum(x*w)/sum(w)
}
metric_definition<-'Squared Pearson correlation after refitting ordinary fixed-effect projections in the evaluation group; current liability multiplier is nominal threshold scale * residual outcome variance / binary outcome variance'

original_compute_all_metrics<-compute_all_metrics
subset_design<-function(C,ix)if(is.list(C))lapply(C,function(x)x[ix,,drop=FALSE])else C[ix,,drop=FALSE]
compute_all_metrics<-function(Y,S,C){
 if(!is.list(C))return(original_compute_all_metrics(Y,S,C))
 z<-lapply(seq_len(ncol(Y)),function(i)original_compute_all_metrics(Y[,i,drop=FALSE],S[,i,drop=FALSE],C[[colnames(Y)[i]]]))
 ans<-list();for(nm in c('r','r2','adjustment','rank','n_cases','n_controls'))ans[[nm]]<-setNames(vapply(z,function(a)as.numeric(a[[nm]]),numeric(1)),colnames(Y));ans
}
metric_definition<-'Squared partial correlation conditional on disease-specific expanded covariates; primary liability scale uses the complete new WB multiplier unchanged across populations.'
