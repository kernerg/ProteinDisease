source(file.path(Sys.getenv("CANONICAL_PAPER_ROOT"), "workflow/secondary/medication_adjustment/common.R"))
P <- Sys.getenv("CANONICAL_PAPER_ROOT")
Sys.setenv(PROTEINDISEASE_PAPER_PACKAGE_ROOT=P)
source(file.path(P,'core/model/lowrank_multivariate_inference.R'))
source(file.path(P,'core/model/unbounded_univariate_lowrank_reml.R'))
source('design.R'); source('calibration.R')
a <- inputs(); members <- fread('selected_pooled_class_members.tsv',data.table=FALSE)
mode <- commandArgs(TRUE)[1]
task <- as.integer(Sys.getenv('SLURM_ARRAY_TASK_ID'))
if(mode=='pilot') {cd<-c('E11','N18','I10')[task];b<-0L} else {
 j<-task+as.integer(commandArgs(TRUE)[2]);cd<-a$codes[j%%125L+1L];b<-j%/%125L
}
root <- '02_pdv/secondary/robustness'
dir.create(file.path(root,'results'),recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(root,'fits'),recursive=TRUE,showWarnings=FALSE)
dest <- file.path(root,'results',sprintf('%s_%02d.tsv',cd,b))
if(file.exists(dest))quit(save='no')
keep <- which(b==0L|a$group!=b)
design <- expanded_design(a,members,cd,fit_rows=keep)
C <- design$C[keep,,drop=FALSE];raw<-a$Y[[cd]][keep,,drop=FALSE]
Y <- cbind(D0_10=raw[,3]-raw[,1],C0=raw[,1])
ref <- fread(file.path('02_pdv/primary/disease_fits',sprintf('%s_%02d.tsv',cd,b)))
stopifnot(nrow(ref)==1L,ref$n_incident==sum(Y[,1]))
X <- readRDS(a$d$files$canonical_X)
F <- X[a$d$canonical_row_index[keep],,drop=FALSE]/sqrt(a$d$full_kernel_denominator)
rm(X);gc()
cached_control <- file.path(root,'fits',paste0(cd,'_failed_control.rds'))
if(b==0L && file.exists(cached_control)) {
 cached <- readRDS(cached_control);x<-cached$input;f<-cached$fit
 stopifnot(abs(cached$reference$PDV-ref$PDV)<1e-12)
 g<-list(lambda=x$lambda,ne=length(x$lambda)+x$n_perp,n_perp=x$n_perp)
 psd<-fit_multivariate_lowrank_reml(x,maxit=4000L)
} else {
 g <- geometry(F,C);x<-input_y(g,Y)
 x$metadata$model_type<-'bivariate';x$metadata$k<-0L;x$metadata$mode<-'full'
 direct <- fit_unbounded_reml_direct_psd(x,target_dims=1L,maxit=4000L)
 f <- direct$fit
 if(!isTRUE(f$fit_ok)) f<-fit_one(g,Y,ref$full_factor,g$ne)$fit
 psd <- direct$psd_fit
}
stopifnot(isTRUE(f$fit_ok),isTRUE(psd$fit_ok))
kt <- sum(g$lambda)/g$ne;vp<-f$Sigma_P[1,1]*kt;ve<-f$Sigma_E[1,1]
primary <- vp*ref$full_factor
# Bound numerical replay differences below 5% of the existing disease JK
# uncertainty, with an absolute ceiling of 0.5 percentage points. Also audit
# the likelihood after substituting the saved incident component. Paired
# secondary effects use a common refitted comparator. Record every control.
reference_P <- f$Sigma_P
reference_P[1,1] <- ref$PDV/(kt*ref$full_factor)
reference_nll <- unbounded_reml_fullK_nll_from_covariances(x,reference_P,f$Sigma_E)
if(is.list(reference_nll)) reference_nll <- reference_nll$nll
likelihood_gap <- as.numeric(reference_nll)-f$nll
reference_SE <- fread('02_pdv/primary/disease_summary.tsv')[code==cd,jackknife_se]
control_tolerance <- min(.005,.05*reference_SE)
control_passed <- is.finite(likelihood_gap) && abs(primary-ref$PDV)<control_tolerance && abs(likelihood_gap)<.1
dir.create(file.path(root,'control_audit'),showWarnings=FALSE)
fwrite(data.table(code=cd,replicate=b,primary_reference=ref$PDV,primary_replay=primary,
 difference=primary-ref$PDV,reference_JK_SE=reference_SE,tolerance=control_tolerance,likelihood_gap=likelihood_gap,control_passed=control_passed),
 file.path(root,'control_audit',sprintf('%s_%02d.tsv',cd,b)),sep='\t')
if(!control_passed && b==0L)saveRDS(list(input=x,fit=f,reference=ref),file.path(root,'fits',paste0(cd,'_failed_control.rds')))
if(!control_passed)message('Historical agreement flag retained for review: ',cd,' deletion ',b)
# Same phenotype/protein residualization; only liability calibration changes.
linear <- fit_age_linear_temporal_model(raw[,1],raw[,2],raw[,3],C[,'AGE'])
lin_b <- linear$T-linear$gamma*outer(C[,'AGE'],c(0,5,10),'+')
age_factor <- interval_factors(raw,lin_b)$factor[4]
K <- colMeans(raw);D <- dnorm(qnorm(1-K[3]))-dnorm(qnorm(1-K[1]))
p <- mean(Y[,1]); unaware_scale<-p*(1-p)/D^2
unaware <- vp/(vp+ve)*unaware_scale
analytical_se <- NA_real_
if(b==0L) {
 ai<-bivariate_ai_vcov_sufficient(x,f)
 gradient<-c(kt*ref$full_factor,rep(0,5))
 analytical_se<-sqrt(drop(t(gradient)%*%ai$vcov%*%gradient))
 stopifnot(is.finite(analytical_se),analytical_se>0)
}
# Risk-set sensitivity: same full-population calibration convention as the
# original paper; subset the frozen kernel without renormalizing its features.
rs <- which(raw[,1]==0)
rg <- geometry(F[rs,,drop=FALSE],C[rs,,drop=FALSE])
yr <- qr.resid(rg$qrC,Y[rs,1]);rz<-drop(crossprod(rg$U,yr))
yperp<-sum(yr^2)-sum(rz^2);stopifnot(yperp> -1e-7)
rf <- fit_univariate_unbounded_lowrank_reml_spectral(rz,max(0,yperp),rg$lambda,rg$n_perp,rg$ne,maxit=1200L)
stopifnot(isTRUE(rf$fit_ok))
riskset <- rf$Vg*rf$kernel_trace*ref$full_factor
out <- data.table(code=cd,replicate=b,n_incident=sum(Y[,1]),N=nrow(Y),N_risk=length(rs),
 primary=primary,primary_reference=ref$PDV,unaware_transform=unaware,age_only_transform=vp*age_factor,
 PSD_constrained=psd$Sigma_P[1,1]*kt*ref$full_factor,riskset_univariate=riskset,
 SE_analytical=analytical_se,full_factor=ref$full_factor,age_factor=age_factor,
 unaware_scale=unaware_scale,primary_control_difference=primary-ref$PDV,primary_control_nll_gap=likelihood_gap,primary_agreement_flag=!control_passed)
fwrite(out,paste0(dest,'.tmp'),sep='\t');stopifnot(file.rename(paste0(dest,'.tmp'),dest))
if(b==0L) saveRDS(list(input=x,fit=f,psd_fit=psd,riskset_fit=rf,covariates=colnames(C)),file.path(root,'fits',paste0(cd,'.rds')),compress=FALSE)
