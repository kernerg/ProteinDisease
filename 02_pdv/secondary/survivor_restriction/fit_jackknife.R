source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'shared/section_paths.R'))
pd_require_compute()
pd_work_directory('02_pdv/secondary/survivor_restriction')
# One disease and survivor cohort per task. Both cohorts use the same
# baseline/5-year bivariate REML and the same two-boundary calibration.
suppressPackageStartupMessages(library(data.table))
P <- pd_code_file('shared/legacy')
E <- pd_code_file('shared')
source(file.path(P,'workflow/secondary/medication_adjustment/common.R'))
source(file.path(E,'design.R'))
# The production monotone quadratic-age calibration is generalized from
# three boundaries to two, so neither cohort uses information after year 5.
ct <- paste(readLines(file.path(E,'calibration.R')),collapse='\n')
ct <- sub('t <- c(0,5,10)','t <- c(0,5)',ct,fixed=TRUE)
ct <- sub('span <- max(age)+10-lo','span <- max(age)+5-lo',ct,fixed=TRUE)
ct <- sub('category <- 4L-rowSums(raw)','category <- 3L-rowSums(raw)',ct,fixed=TRUE)
ct <- sub('all(z$b[,1]>=z$b[,2]),all(z$b[,2]>=z$b[,3])','all(z$b[,1]>=z$b[,2])',ct,fixed=TRUE)
eval(parse(text=ct))
stopifnot(file.exists('INPUTS_VALIDATED'))
z <- readRDS('analysis_inputs.rds');a <- z$inputs
members <- fread(pd_members_file(),data.table=FALSE)
# One array task processes one deletion and cohort, loading the protein
# matrix once. Each disease is checkpointed separately for safe resumption.
task <- as.integer(commandArgs(TRUE)[1]);stopifnot(task%in%1:100)
replicate <- (task-1L)%%50L+1L
is_A <- task<=50L
cohort <- if(is_A)'10y_survivors' else '5y_survivors'
jk <- readRDS('jackknife_groups.rds')
stopifnot(file.exists('JACKKNIFE_GROUPS_VALIDATED'),identical(jk$eid,a$eid))
keep <- if(is_A)z$A_rows else seq_along(a$eid)
keep <- keep[jk$group[keep]!=replicate]
stopifnot(length(keep)>0L,all(jk$group[keep]!=replicate))
X <- readRDS(z$canonical_X)
F <- X[z$row_index[keep],,drop=FALSE]/sqrt(z$denominator)
rm(X);gc()
dir.create('jackknife_fits',showWarnings=FALSE)
last_C <- NULL;last_g <- NULL
fit_codes <- if(Sys.getenv('SURV_PILOT')=='1')unique(c(a$codes[1],'E11','I10')) else a$codes
for(cd in fit_codes){
 dest <- file.path('jackknife_fits',sprintf('%s_%s_%02d.tsv',cd,cohort,replicate))
 if(file.exists(dest))next
 d <- expanded_design(a,members,cd,fit_rows=keep)
 C <- d$C[keep,,drop=FALSE];raw <- a$Y[[cd]][keep,,drop=FALSE]
 cal <- fit_age_quadratic_threshold(raw,C,d$age_center,list(T=qnorm(1-mean(raw[,1]))+.05*mean(C[,'AGE']),gamma=.05))
 y <- raw[,2]-raw[,1];p <- mean(y)
 K <- mean(pnorm(cal$b[,1])-pnorm(cal$b[,2]))
 D <- mean(dnorm(cal$b[,2])-dnorm(cal$b[,1]))
 fac <- (K*(1-K)/(p*(1-p)*D))^2
 stopifnot(is.finite(fac),fac>0)
 # Reuse only an exactly identical adjusted protein geometry.
 if(is.null(last_C)||!identical(C,last_C)){
  last_g <- NULL;gc();last_g <- geometry(F,C);last_C <- C
 }
 g <- last_g
 f <- fit_one(g,cbind(D0_5=y,C0=raw[,1]),fac,g$ne)
 out <- data.table(code=cd,cohort=cohort,replicate=replicate,N=length(keep),n_prevalent=sum(raw[,1]),n_incident=sum(y),PDV=f$H,factor=fac,K=K,D=D,calibration_nll=cal$nll,fit_ok=f$fit$fit_ok,nll=f$fit$nll)
 fwrite(out,paste0(dest,'.tmp'),sep='\t');stopifnot(file.rename(paste0(dest,'.tmp'),dest))
 message('Completed ',cohort,' deletion ',replicate,' disease ',cd)
}
