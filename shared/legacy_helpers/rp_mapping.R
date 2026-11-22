fit_observed_mapping<-function(dt,Sp,Se,scales,assumed_rho=0,method='two_component',Q=Q16,liability_model='age_linear'){
 probs<-CALIBRATION$probabilities;w<-CALIBRATION$weights
 sc<-as.data.table(scales);intervals<-c('prevalent','0-5 years','5-10 years');multipliers<-vapply(intervals,function(iv){v<-sc$scale[sc$interval==iv & sc$liability_model==liability_model];if(length(v)!=1||!is.finite(v))stop('Missing observed-data liability scale');v},1.)
 h<-vapply(seq_along(intervals),function(j){row<-sc[sc$interval==intervals[j] & sc$liability_model==liability_model];liability_variance_from_components(Sp[j,j],Se[j,j],liability_scale_with_normalization(row))},numeric(1));if(any(!is.finite(h)|h<=0|h>=1))stop('Estimated PDV outside (0,1); no silent truncation')
 r<-corcov(Sp);if(!is.finite(r))stop('Raw observed-scale correlation undefined');trace<-list();done<-FALSE;out_of_range<-FALSE
 for(it in 1:30){rin<-max(-1,min(1,r));mix<-mixture_matrix(h,rin,assumed_rho);th<-calibrate(probs,mix$R,Q);A<-A_from_total(th,mix$R,w,Q);if(method=='two_component'){ratio<-sqrt(h[1]/h[2]);k<--(A[3,1]*ratio+A[3,2])/(A[2,1]*ratio+A[2,2]);ve<-Sp[2,2];vl<-Sp[3,3];cv<-Sp[2,3];v<-vl+2*k*cv+k*k*ve;rn<-if(v>0)(cv+k*ve)/sqrt(ve*v)else NA_real_}else{Ai<-solve(A);SG<-Ai%*%Sp%*%t(Ai);rn<-corcov(SG);k<-NA_real_}
 if(!is.finite(rn))stop('Correction undefined');trace[[it]]<-data.table(iteration=it,r_input=r,r_for_mapping=rin,r_output=rn,k=k,calibration_error=th$max_calibration_error,condition=kappa(A));if(abs(rn-r)<1e-5){done<-TRUE;break};r<-(r+rn)/2
 }
 list(r=rn,k=k,converged=done,h=h,trace=rbindlist(trace),A=A,rho=assumed_rho,method=method,outside_range=abs(rn)>1,probabilities=probs,weights=w,thresholds=th)
}
