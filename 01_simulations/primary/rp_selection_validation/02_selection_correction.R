#!/usr/bin/env Rscript
# One corrected binary simulation, including the full-functional analytical SE.
# This consumes a saved binary/REML fit; it does not fit another disease model.
suppressPackageStartupMessages(library(data.table))
args<-commandArgs(TRUE);stopifnot(length(args)==2L)
e<-new.env(parent=baseenv());sys.source(args[1],e);cfg<-as.list(e)
root<-file.path(cfg$SIMULATION_RP_SELECTION_ROOT)
P<-file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'shared/legacy')
for(f in c('lowrank_multivariate_reml.R','liability_scale.R','unbounded_lowrank_reml.R',
           'trivariate_unbounded_temporal_inference.R','trivariate_unbounded_temporal_onestep.R'))
  source(file.path(P,'core/model',f))
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'01_simulations/shared/selection_mapping.R'))
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'01_simulations/shared/selection_onestep.R'))
id<-as.integer(args[2]);OUT<-file.path(root,'analytical');dir.create(file.path(OUT,'results'),recursive=TRUE,showWarnings=FALSE)
if(file.exists(file.path(OUT,'results',paste0(id,'.tsv'))))quit(save='no')
tryCatch({
 tasks<-fread(file.path(root,'correction_tasks.tsv'));task<-tasks[id]
 zz<-readRDS(file.path(root,'binary/results',sprintf('task_%05d.rds',task$task_id)))
 step<-trivariate_unbounded_temporal_onestep_r(zz$input_interval,zz$psd_fit)
 V<-step$vcov;stopifnot(identical(dim(V),c(12L,12L)),all(is.finite(V)),all(diag(V)>0))
 base<-zz$psd_fit;dt<-as.data.frame(zz$binary_outcomes);sc<-zz$liability_scales
 f<-final_one_step(zz$input_interval,base,dt,sc,1,'age_linear','three_component',0,step)
 # Avoid data.table ambiguity with the worker's id.
 # Keep phenotype-derived probability calibration and liability scales fixed,
 # but re-estimate all covariance-dependent mixing coefficients at each perturbation.
 map<-SIM_ENV$fit_observed_mapping;bb<-as.list(body(map));j<-which(vapply(bb,function(a)grepl('^sc <- as.data.table',paste(deparse(a),collapse=' ')),TRUE));stopifnot(length(j)==1)
 en<-new.env(parent=environment(map));en$.PROBS<-f$mapping$probabilities;en$.WEIGHTS<-f$mapping$weights
 body(map)<-as.call(c(list(as.name('{'),quote(probs<-.PROBS),quote(w<-.WEIGHTS)),bb[j:length(bb)]));environment(map)<-en
 txt<-paste(deparse(body(map)),collapse='\n');txt<-gsub('1:30','1:120',txt,fixed=TRUE);txt<-gsub('1e-0?5','1e-9',txt);body(map)<-parse(text=txt)[[1]]
 idx<-c(3,1,2);P0<-base$Sigma_P;E0<-base$Sigma_E
 F<-function(v){Sp<-P0+unbounded_reml_unpack_raw_sym(v[1:6],3);Se<-E0+unbounded_reml_unpack_raw_sym(v[7:12],3);a<-map(dt,Sp[idx,idx],Se[idx,idx],sc,method='three_component',assumed_rho=0);if(!a$converged||!is.finite(a$r))stop('Perturbed mapping failed');a$r}
 sdtheta<-sqrt(diag(V));zero<-rep(0,12);base_tight<-F(zero);stopifnot(abs(base_tight-f$corrected_plugin)<5e-5)
 grad<-function(eps)vapply(1:12,function(k){v<-zero;v[k]<-eps*sdtheta[k];(F(v)-F(-v))/(2*eps)},0.)
 ans<-NULL
 for(ep in c(.01,.0025,.000625)){
  g1<-grad(ep);g2<-grad(ep/2);err<-sqrt(sum((g2-g1)^2));rel<-err/max(sqrt(sum(g2^2)),1e-8)
  if(is.finite(rel)&&rel<.01){ans<-list(g=g2,error=err,relative_error=rel,epsilon=ep/2);break}
 }
 if(is.null(ans))stop('Full corrected-functional gradient unstable')
 C<-V/outer(sdtheta,sdtheta);variance<-drop(t(ans$g)%*%C%*%ans$g);stopifnot(is.finite(variance),variance>0)
 update_from_gradient<-sum(ans$g*step$delta/sdtheta)
 # This is the same first-order one-step functional used for the point estimate.
 # The conditional delta variance uses grad F' V grad F; no reuse of the raw-r SE.
 res<-data.table(id=id,task_id=task$task_id,true_r=task$generating_rP,estimate=f$corrected_one_step,plugin=f$corrected_plugin,SE=sqrt(variance),raw_estimate=step$r_onestep,raw_SE=step$r_se,information_method=step$method,gradient_error=ans$error,gradient_relative_error=ans$relative_error,gradient_epsilon=ans$epsilon,tight_mapping_shift=base_tight-f$corrected_plugin,one_step_delta=f$one_step_delta,gradient_one_step_delta=update_from_gradient,one_step_derivative_agreement=update_from_gradient-f$one_step_delta,status='passed',SE_method='conditional_full_selection_functional_delta',normalization_version='adjusted_observed_variance_v1')
 fwrite(res,file.path(OUT,'results',paste0(id,'.tsv')),sep='\t');saveRDS(list(gradient_scaled=ans$g,vcov=V,point=f,diagnostics=res),file.path(OUT,'results',paste0(id,'.rds')))
},error=function(e){fwrite(data.table(id=id,true_r=if(exists('task'))task$generating_rP else NA_real_,status='failed',reason=conditionMessage(e)),file.path(OUT,'results',paste0(id,'.tsv')),sep='\t');stop(e)})
