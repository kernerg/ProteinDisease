#!/usr/bin/env Rscript
# One normalized PDV simulation. Both transformations use the same fitted Vp.
suppressPackageStartupMessages(library(data.table))
a<-commandArgs(TRUE);stopifnot(length(a)==2L)
e<-new.env(parent=baseenv());sys.source(a[1],e);cfg<-as.list(e)
pkg<-file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'shared/legacy')
source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'01_simulations/shared/simulation_helpers.R'))
for(f in c('lowrank_multivariate_reml.R','liability_scale.R','unbounded_lowrank_reml.R'))source(file.path(pkg,'core/model',f))
source(file.path(pkg,'workflow/legacy/fresh_build/01_simulation_functions.R'))
source(file.path(pkg,'workflow/legacy/fresh_build/liability_scales.R'))
root<-cfg$SIMULATION_NORMALIZATION_ROOT;t<-fread(file.path(root,'tasks.tsv'))[task==as.integer(a[2])]
stopifnot(nrow(t)==1L);age_r2<-t$age_r2;b<-t$replicate
file<-file.path(root,'fits',sprintf('%03d.tsv',t$task));dir.create(dirname(file),showWarnings=FALSE)
if(file.exists(file))quit(save='no')
g<-readRDS(file.path(root,'geometry.rds'))
 gamma<-sqrt(age_r2/(1-age_r2)/var(g$age));seed<-20261017+as.integer(age_r2*100000)+b
 G<-sim_kernel_random_effect(g,.2,seed+101L);E<-as.numeric(sim_residual_random_effect(g,matrix(.8,1,1),seed+211L));tr<-sim_age_linear_traits(G+E,g$age,gamma,.05)
 af<-fit_age_linear_temporal_model(tr$C0,tr$C5,tr$C10,g$age);dt<-data.table(C0=tr$C0,C5=tr$C5,C10=tr$C10,AGE=g$age);sc<-make_scales_v5(dt,af)$table;sc10<-sim_scale_row(sc,'0-10 years','age_linear')
 inp<-sim_make_model_input(g,cbind(C0=tr$C0,C10=tr$C10),c('C0','C10'),sc,'LOCAL_CHECK')
 fit<-fit_bivariate_unbounded_lowrank_reml(inp,reference_fit=NULL,maxit=1800L);q<-sim_component_pdv(fit$fit,fit$input_interval,c(1,0),sc10$scale)
 D<-sc10$D;Dtrue<-mean(dnorm(tr$T-gamma*(g$age+10))-dnorm(tr$T-gamma*g$age));p<-mean(tr$C10-tr$C0)
 ans<-data.table(age_r2=age_r2,replicate=b,N=g$N,P=g$P,truth=.2,fit_ok=isTRUE(fit$fit$fit_ok),old=q$pdv_liability,new=q$pdv_liability*(q$vp+q$ve)/(p*(1-p)),new_oracle_D=q$vp/Dtrue^2,Vp=q$vp,Ve=q$ve,observed_variance=q$vp+q$ve,binary_variance=p*(1-p),D=D,Dtrue=Dtrue,K=sc10$K,p=p)

K0<-mean(tr$C0);K10<-mean(tr$C10)
D_age_unaware<-dnorm(qnorm(1-K10))-dnorm(qnorm(1-K0))
Kinc<-K10-K0
ans[,`:=`(prevalence_C0=K0,prevalence_C10=K10,D_age_unaware=D_age_unaware,
          age_unaware=(q$vp/(q$vp+q$ve))*p*(1-p)/D_age_unaware^2,
          normalization_version='adjusted_observed_variance_v1')]
fwrite(ans,file,sep='\t')
