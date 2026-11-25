# Production Gaussian quadrature and complete binary selection correction.
# No generating parameters are supplied to the estimator.
liability_normalization_version <- "adjusted_observed_variance_v1"
liability_scale_with_normalization <- function(row) {
  sc <- as.numeric(row$scale[1])
  aware <- as.character(row$liability_model[1]) %in% c("age_linear", "all_fixed_effects")
  if (aware) {
    p <- as.numeric(row$sample_fraction[1])
    if (length(p)!=1L || !is.finite(p) || p<=0 || p>=1)
      stop("Covariate-aware normalization requires sample_fraction in (0,1)")
    attr(sc,"binary_variance") <- p*(1-p)
  }
  sc
}
liability_variance_from_components <- function(vp, ve, scale) {
  bv <- attr(scale,"binary_variance",exact=TRUE)
  if (!is.null(bv)) return(as.numeric(scale)*vp/bv)
  as.numeric(scale)*vp/(vp+ve)
}
liability_variance_gradient <- function(vp, ve, scale) {
  vp<-as.numeric(vp);ve<-as.numeric(ve)
  bv <- attr(scale,"binary_variance",exact=TRUE)
  if (!is.null(bv)) return(c(vp=as.numeric(scale)/bv,ve=0))
  c(vp=as.numeric(scale)*ve/(vp+ve)^2,ve=-as.numeric(scale)*vp/(vp+ve)^2)
}


quad<-function(n){j<-seq_len(n-1);b<-j/sqrt(4*j*j-1);J<-matrix(0,n,n);J[cbind(j,j+1)]<-b;J[cbind(j+1,j)]<-b;ee<-eigen(J,symmetric=TRUE);list(nodes=ee$values,weights=2*ee$vectors[1,]^2)}
Q16<-quad(16);Q32<-quad(32)
bvn<-function(x,y,r,Q=Q16){ans<-pnorm(x)*pnorm(y);if(abs(r)<1e-14)return(ans);for(j in seq_along(Q$nodes)){u<-(Q$nodes[j]+1)*r/2;ans<-ans+Q$weights[j]*r/2*exp(-(x*x-2*u*x*y+y*y)/(2*(1-u*u)))/(2*pi*sqrt(1-u*u))};ans}
tri_cdf<-function(t0,t1,t2,R,Q=Q16){p0<-pnorm(t0);u<-outer(p0,(Q$nodes+1)/2);x<-qnorm(pmax(pmin(u,1-1e-15),1e-15));s1<-sqrt(1-R[1,2]^2);s2<-sqrt(1-R[1,3]^2);rho<-(R[2,3]-R[1,2]*R[1,3])/(s1*s2);a<-sweep(-R[1,2]*x,1,t1,'+')/s1;b<-sweep(-R[1,3]*x,1,t2,'+')/s2;f<-matrix(bvn(as.vector(a),as.vector(b),rho,Q),nrow=length(t0));p0/2*as.numeric(f%*%Q$weights)}
mixture_matrix<-function(h,r,rho){Sg<-diag(h);Sg[1,2]<-Sg[2,1]<-sqrt(h[1]*h[2]);Sg[1,3]<-Sg[3,1]<-r*sqrt(h[1]*h[3]);Sg[2,3]<-Sg[3,2]<-r*sqrt(h[2]*h[3]);Se<-diag(1-h);Se[2,3]<-Se[3,2]<-rho*sqrt((1-h[2])*(1-h[3]));list(G=Sg,R=Sg+Se)}
calibrate<-function(probs,R,Q=Q16){t0<-qnorm(1-probs[,1]);lo<-rep(-9,length(t0));hi<-rep(9,length(t0));target<-pnorm(t0)*(1-probs[,2]);for(i in 1:35){m<-(lo+hi)/2;f<-bvn(t0,m,R[1,2],Q);lo<-ifelse(f<target,m,lo);hi<-ifelse(f>=target,m,hi)};t1<-(lo+hi)/2;target<-target*(1-probs[,3]);lo[]<--9;hi[]<-9;for(i in 1:35){m<-(lo+hi)/2;f<-tri_cdf(t0,t1,m,R,Q);lo<-ifelse(f<target,m,lo);hi<-ifelse(f>=target,m,hi)};t2<-(lo+hi)/2;list(t0=t0,t1=t1,t2=t2,max_calibration_error=max(abs(tri_cdf(t0,t1,t2,R,Q)-target)))}
A_from_total<-function(th,R,w,Q=Q16){tt<-cbind(th$t0,th$t1,th$t2);A<-matrix(0,3,3);A[1,1]<-sum(w*dnorm(tt[,1]));mu<-function(j,k)(tt[,j]-R[j,k]*tt[,k])/sqrt(1-R[j,k]^2);cr<-function(i,j,k)(R[i,j]-R[i,k]*R[j,k])/sqrt((1-R[i,k]^2)*(1-R[j,k]^2));A[2,1]<--sum(w*dnorm(tt[,1])*(1-pnorm(mu(2,1))));A[2,2]<-sum(w*dnorm(tt[,2])*pnorm(mu(1,2)));A[3,1]<--sum(w*dnorm(tt[,1])*(pnorm(mu(2,1))-bvn(mu(2,1),mu(3,1),cr(2,3,1),Q)));A[3,2]<--sum(w*dnorm(tt[,2])*(pnorm(mu(1,2))-bvn(mu(1,2),mu(3,2),cr(1,3,2),Q)));A[3,3]<-sum(w*dnorm(tt[,3])*bvn(mu(1,3),mu(2,3),cr(1,2,3),Q));A}
corcov<-function(S){if(any(!is.finite(S))||S[2,2]<=0||S[3,3]<=0)return(NA_real_);S[2,3]/sqrt(S[2,2]*S[3,3])}
# This estimator accepts observed phenotypes, covariates, REML covariances and fitted scale estimates only.
# No generating scores, thresholds, correlations, variances or simulation seeds enter here.

fit_observed_mapping<-function(dt,Sp,Se,scales,assumed_rho=0,method='two_component',grid_size=21L,Q=Q16){
 C<-cbind(1,as.numeric(scale(dt$AGE)));Y<-cbind(dt$C0,dt$C5-dt$C0,dt$C10-dt$C5);risk<-list(rep(TRUE,nrow(dt)),dt$C0==0,dt$C5==0);fits<-lapply(1:3,function(j)glm.fit(C[risk[[j]],,drop=FALSE],Y[risk[[j]],j],family=binomial('probit')));if(any(!vapply(fits,function(f)isTRUE(f$converged)&&all(is.finite(f$coefficients)),TRUE)))stop('Covariate probit calibration failed')
 ord<-order(dt$AGE);bin<-integer(nrow(dt));bin[ord]<-pmin(grid_size,ceiling(seq_len(nrow(dt))*grid_size/nrow(dt)));cg<-rowsum(C,bin)/as.numeric(table(bin));w<-as.numeric(table(bin))/nrow(dt);probs<-sapply(fits,function(f)pnorm(cg%*%f$coefficients));if(any(probs<1e-6|probs>1-1e-6))stop('Extreme fitted risk probabilities')
 sc<-as.data.table(scales);intervals<-c('prevalent','0-5 years','5-10 years');multipliers<-vapply(intervals,function(iv){v<-sc[interval==iv & liability_model=='age_linear',scale];if(length(v)!=1||!is.finite(v))stop('Missing observed-data liability scale');v},1.)
 h<-vapply(seq_along(intervals),function(j){row<-sc[interval==intervals[j] & liability_model=='age_linear'];liability_variance_from_components(Sp[j,j],Se[j,j],liability_scale_with_normalization(row))},numeric(1));if(any(!is.finite(h)|h<=0|h>=1))stop('Estimated PDV outside (0,1); no silent truncation')
 r<-corcov(Sp);if(!is.finite(r))stop('Raw observed-scale correlation undefined');trace<-list();done<-FALSE;out_of_range<-FALSE
 for(it in 1:30){rin<-max(-1,min(1,r));mix<-mixture_matrix(h,rin,assumed_rho);th<-calibrate(probs,mix$R,Q);A<-A_from_total(th,mix$R,w,Q);if(method=='two_component'){ratio<-sqrt(h[1]/h[2]);k<--(A[3,1]*ratio+A[3,2])/(A[2,1]*ratio+A[2,2]);ve<-Sp[2,2];vl<-Sp[3,3];cv<-Sp[2,3];v<-vl+2*k*cv+k*k*ve;rn<-if(v>0)(cv+k*ve)/sqrt(ve*v)else NA_real_}else{Ai<-solve(A);SG<-Ai%*%Sp%*%t(Ai);rn<-corcov(SG);k<-NA_real_}
 if(!is.finite(rn))stop('Correction undefined');trace[[it]]<-data.table(iteration=it,r_input=r,r_for_mapping=rin,r_output=rn,k=k,calibration_error=th$max_calibration_error,condition=kappa(A));if(abs(rn-r)<1e-5){done<-TRUE;break};r<-(r+rn)/2
 }
 list(r=rn,k=k,converged=done,h=h,trace=rbindlist(trace),A=A,rho=assumed_rho,method=method,outside_range=abs(rn)>1,probabilities=probs,weights=w,thresholds=th)
}
