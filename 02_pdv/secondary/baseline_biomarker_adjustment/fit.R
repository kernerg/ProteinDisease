source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'shared/section_paths.R'))
pd_require_compute()
pd_load_primary()
pd_work_directory('02_pdv/secondary/baseline_biomarker_adjustment')
# One disease/deletion per task; refit baseline and two biomarker adjustments.

stopifnot(file.exists('INPUTS_COMPLETE'))
a<-inputs();bm<-readRDS('biomarkers.rds');stopifnot(identical(bm$eid,a$eid))
task<-as.integer(commandArgs(TRUE)[1]);stopifnot(task%in%1:102)
code<-c('E11','N18')[(task-1L)%/%51L+1L];replicate<-(task-1L)%%51L
info<-bm$biomarkers[[code]]
keep<-which(info$valid & (replicate==0L|a$group!=replicate))
members<-fread(pd_members_file(),data.table=FALSE)
d<-expanded_design(a,members,code,fit_rows=keep);C0<-d$C[keep,,drop=FALSE]
raw<-a$Y[[code]][keep,,drop=FALSE];Y<-cbind(D0_10=raw[,3]-raw[,1],C0=raw[,1])
v<-info$value[keep]
# Standardization changes units, not the span of the fitted linear/spline terms.
linear_term<-matrix((v-mean(v))/sd(v),ncol=1,dimnames=list(NULL,'biomarker_linear'))
spline_terms<-splines::ns(v,knots=info$knots,Boundary.knots=info$Boundary.knots)
colnames(spline_terms)<-paste0('biomarker_spline',1:3)
designs<-list(primary=C0,biomarker_linear=cbind(C0,linear_term),biomarker_spline=cbind(C0,spline_terms))
dir.create('fits',showWarnings=FALSE)
paths<-file.path('fits',sprintf('%s_%02d_%s.tsv',code,replicate,names(designs)))
if(all(file.exists(paths)))quit(save='no',status=0)
X<-readRDS(a$d$files$canonical_X)
F<-X[a$d$canonical_row_index[keep],,drop=FALSE]/sqrt(a$d$full_kernel_denominator);rm(X);gc()
linear_age<-fit_age_linear_temporal_model(raw[,1],raw[,2],raw[,3],C0[,'AGE'])
for(name in names(designs)){
 dest<-file.path('fits',sprintf('%s_%02d_%s.tsv',code,replicate,name))
 if(file.exists(dest))next
 C<-designs[[name]];stopifnot(all(is.finite(C)),qr(C)$rank==ncol(C))
 cal<-fit_age_quadratic_threshold(raw,C,d$age_center,linear_age)
 factor<-subset(interval_factors(raw,cal$b),interval=='full')$factor
 g<-geometry(F,C);fit<-fit_one(g,Y,factor,g$ne)
 fixed_variance<-mean((cal$b[,1]-mean(cal$b[,1]))^2)
 CPDV<-fixed_variance/(1+fixed_variance)
 out<-data.table(code=code,replicate=replicate,design=name,N=length(keep),n_prevalent=sum(raw[,1]),n_incident=sum(Y[,1]),PDV_residual=fit$H,CPDV=CPDV,protein_total_liability=fit$H/(1+fixed_variance),factor=factor,n_covariates=ncol(C),fit_ok=fit$fit$fit_ok,nll=fit$fit$nll,threshold_nll=cal$nll)
 fwrite(out,paste0(dest,'.tmp'),sep='\t');stopifnot(file.rename(paste0(dest,'.tmp'),dest))
 if(replicate==0L)saveRDS(list(fit=fit$fit,calibration=cal,columns=colnames(C)),file.path('fits',paste0(code,'_',name,'_point_fit.rds')),compress=FALSE)
 rm(g,fit,cal);gc()
 message('Completed ',code,' deletion ',replicate,' ',name)
}
