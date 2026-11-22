source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT", unset=Sys.getenv("PD_EXPANDED_CODE_ROOT")), "shared/legacy_helpers/temporal_marginal.R"))
for(f in c('lowrank_multivariate_reml.R','unbounded_lowrank_reml.R','trivariate_unbounded_temporal_inference.R','trivariate_unbounded_temporal_onestep.R'))source(file.path(P,'core/model',f))
FINAL_ROOT<-file.path(Sys.getenv("PD_AUXILIARY_RESULTS_ROOT"), "rp_final_oct15")
SIM_ENV<-new.env(parent=.GlobalEnv);sys.source(file.path(Sys.getenv("PD_EXPANDED_CODE_ROOT", unset=Sys.getenv("PD_EXPANDED_CODE_ROOT")), "shared/legacy_helpers/temporal_feasible.R"),SIM_ENV)
# F(theta) is the complete marginal-calibration correction, not the raw correlation.
final_functional<-function(P0,E0,dt,sc,kt,lm,method,rho){
 idx<-c(3,1,2)
 if(lm=='age_linear'){f<-SIM_ENV$fit_observed_mapping(dt,P0[idx,idx]*kt,E0[idx,idx],sc,assumed_rho=rho,method=method)}else{f<-fit_observed_mapping(dt,P0[idx,idx]*kt,E0[idx,idx],sc,assumed_rho=rho,method=method,liability_model=lm)}
 if(!f$converged||!is.finite(f$r))stop('Mixing correction did not converge')
 f
}
final_one_step<-function(input,base,dt,sc,kt,lm,method='two_component',rho=0,step=NULL){
 if(is.null(step))step<-trivariate_unbounded_temporal_onestep_r(input,base)
 if(!isTRUE(step$point_ok)||any(!is.finite(step$delta)))stop('Original Fisher one-step unavailable')
 P0<-base$Sigma_P;E0<-base$Sigma_E;f<-final_functional(P0,E0,dt,sc,kt,lm,method,rho);dp<-unbounded_reml_unpack_raw_sym(step$delta[1:6],3);de<-unbounded_reml_unpack_raw_sym(step$delta[7:12],3)
 # Directional derivative includes changes in the inferred mixing coefficients
 # and auxiliary variance estimates. It is NOT the old scalar r adjustment.
 deriv<-function(eps){a<-final_functional(P0+eps*dp,E0+eps*de,dt,sc,kt,lm,method,rho)$r;b<-final_functional(P0-eps*dp,E0-eps*de,dt,sc,kt,lm,method,rho)$r;(a-b)/(2*eps)}
 ans<-NULL
 for(ep in c(.001,.00025,.0000625)){
  x<-tryCatch({d1<-deriv(ep);d2<-deriv(ep/2);list(delta=d2,error=abs(d1-d2),epsilon=ep/2)},error=function(e)NULL)
  if(!is.null(x)&&is.finite(x$delta)&&x$error<.002){ans<-x;break}
 }
 if(is.null(ans))stop('Corrected-functional directional derivative unstable')
 # Higher quadrature precision checks the nonlinear mapping at the base fit.
 idx<-c(3,1,2);Sp<-P0[idx,idx]*kt;Se<-E0[idx,idx];mix<-mixture_matrix(f$h,max(-1,min(1,f$r)),rho);th<-calibrate(f$probabilities,mix$R,Q32);A<-A_from_total(th,mix$R,f$weights,Q32)
 if(method=='two_component'){rr<-sqrt(f$h[1]/f$h[2]);k<--(A[3,1]*rr+A[3,2])/(A[2,1]*rr+A[2,2]);v<-Sp[3,3]+2*k*Sp[2,3]+k*k*Sp[2,2];r32<-(Sp[2,3]+k*Sp[2,2])/sqrt(Sp[2,2]*v)}else{Ai<-solve(A);r32<-corcov(Ai%*%Sp%*%t(Ai))}
 list(raw=step$r_base,old_one_step=step$r_onestep,corrected_plugin=f$r,corrected_one_step=f$r+ans$delta,one_step_delta=ans$delta,derivative_error=ans$error,epsilon=ans$epsilon,quadrature_error=abs(r32-f$r),passed=is.finite(r32)&&abs(r32-f$r)<.005,step=step,mapping=f)
}
