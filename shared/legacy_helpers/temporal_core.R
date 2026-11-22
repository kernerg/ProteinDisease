source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT", unset=Sys.getenv("PD_EXPANDED_CODE_ROOT")), "shared/legacy_helpers/temporal_final.R"))
THREE_ROOT<-file.path(Sys.getenv("PD_AUXILIARY_RESULTS_ROOT"), "rp_real_three_oct15")
source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT", unset=Sys.getenv("PD_EXPANDED_CODE_ROOT")), "shared/legacy_helpers/temporal_mapping.R"))
# Robust Gaussian tails: preserve linear predictors when pnorm rounds to 0/1.
# No small-probability cutoff and no clipping of fitted probabilities.
calibrate<-function(probs,R,Q=Q16){
 eta<-attr(probs,'eta');t0<-if(is.null(eta))qnorm(probs[,1],lower.tail=FALSE)else -eta[,1]
 noncase<-function(j)if(is.null(eta))1-probs[,j]else pnorm(-eta[,j])
 lo<-rep(-9,length(t0));hi<-rep(9,length(t0));target<-pnorm(t0)*noncase(2)
 for(i in 1:35){m<-(lo+hi)/2;v<-bvn(t0,m,R[1,2],Q);lo<-ifelse(v<target,m,lo);hi<-ifelse(v>=target,m,hi)};t1<-(lo+hi)/2;target<-target*noncase(3);lo[]<--9;hi[]<-9
 for(i in 1:35){m<-(lo+hi)/2;v<-tri_cdf(t0,t1,m,R,Q);lo<-ifelse(v<target,m,lo);hi<-ifelse(v>=target,m,hi)};t2<-(lo+hi)/2
 list(t0=t0,t1=t1,t2=t2,max_calibration_error=max(abs(tri_cdf(t0,t1,t2,R,Q)-target)))
}
make_calibration<-function(dt,C,mode){
 Y<-cbind(dt$C0,dt$C5-dt$C0,dt$C10-dt$C5);risk<-list(rep(TRUE,nrow(dt)),dt$C0==0,dt$C5==0)
 if(mode=='none'){
  p<-matrix(vapply(1:3,function(j)mean(Y[risk[[j]],j]),1.),1,3);stopifnot(all(is.finite(p)),all(p>0&p<1));return(list(probabilities=p,weights=1,n_tail_clusters=sum(p<1e-6|p>1-1e-6),tail_weight=0,converged=TRUE))
 }
 design<-if(mode=='age_only')cbind(1,as.numeric(scale(dt$AGE)))else C
 warnings<-character();fits<-withCallingHandlers(lapply(1:3,function(j)glm.fit(design[risk[[j]],,drop=FALSE],Y[risk[[j]],j],family=binomial('probit'))),warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')})
 stopifnot(all(vapply(fits,function(f)isTRUE(f$converged)&&all(is.finite(f$coefficients)),TRUE)))
 eta<-sapply(fits,function(f)as.numeric(design%*%f$coefficients))
 if(mode=='age_only'){
  ord<-order(dt$AGE);bin<-integer(nrow(dt));bin[ord]<-pmin(21L,ceiling(seq_len(nrow(dt))*21/nrow(dt)));centers<-rowsum(eta,bin)/as.numeric(table(bin));w<-as.numeric(table(bin))/nrow(dt)
 }else{
  set.seed(20261015);km<-withCallingHandlers(kmeans(eta,centers=min(64L,nrow(unique(eta))),iter.max=100,nstart=1),warning=function(x){warnings<<-c(warnings,conditionMessage(x));invokeRestart('muffleWarning')});centers<-km$centers;w<-as.numeric(km$size)/nrow(dt)
 }
 p<-pnorm(centers);attr(p,'eta')<-centers;tail<-apply(p<1e-6|p>1-1e-6,1,any)
 list(probabilities=p,weights=w,n_tail_clusters=sum(tail),tail_weight=sum(w[tail]),min_probability=min(p),max_probability=max(p),converged=TRUE,warnings=unique(warnings))
}
# All three branches use exactly the same all-fixed-effect variance multipliers.
final_functional<-function(P0,E0,dt,sc,kt,lm,method,rho){
 idx<-c(3,1,2);f<-fit_observed_mapping(dt,P0[idx,idx]*kt,E0[idx,idx],sc,assumed_rho=rho,method=method,liability_model='all_fixed_effects');if(!f$converged||!is.finite(f$r))stop('Mixing correction did not converge');f
}
