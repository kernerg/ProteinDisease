#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
a<-commandArgs(TRUE);if(length(a)<1||length(a)>2)stop('Usage: Rscript 08_check_unconstrained_r_examples.R config.R [protein|snp]')
e<-new.env(parent=baseenv());sys.source(normalizePath(a[1]),e);modality<-if(length(a)==2)a[2]else'protein'
rows<-lapply(c('E11','I10','E03'),function(code){
 f<-file.path(e$TEMPORAL_MODEL_D_BROAD_WINDOW_ROOT,modality,code,'temporal_inference.tsv')
 if(!file.exists(f))return(data.table(code=code,status='MISSING',file=f))
 x<-fread(f);g<-function(n,default=NA)if(n%in%names(x)&&nrow(x)==1)x[[n]][1]else default
 point_ok<-isTRUE(g('r_point_estimate_ok'))&&
  identical(g('optimizer_version'),'gcta_like_ai_fisher_score_v8')&&
  is.finite(g('r_temporal'))&&is.finite(g('free_gradient_max'))&&g('free_gradient_max')<1e-7&&
  isTRUE(g('free_total_covariance_valid'))&&is.finite(g('free_min_total_factor'))&&
  g('free_min_total_factor')>as.numeric(g('temporal_r_factor_floor',1e-12))
 se_ok<-isTRUE(g('r_se_ok'))
 test_ok<-isTRUE(g('r1_test_ok'))
 se_checks<-TRUE
 if(se_ok){
  z<-as.numeric(g('z_r_equal_1'));W<-as.numeric(g('Wald_r_equal_1'));p<-as.numeric(g('p_r_equal_1'))
  se_checks<-is.finite(g('r_se'))&&g('r_se')>=0&&is.finite(z)&&is.finite(W)&&is.finite(p)&&p>=0&&p<=1&&
    isTRUE(all.equal(W,z^2,tolerance=1e-8))&&
    isTRUE(all.equal(p,2*pnorm(-abs(z)),tolerance=1e-8))&&test_ok
 }
 status<-if(!point_ok)'FAIL_POINT' else if(se_ok&&se_checks)'PASS_FULL' else 'PASS_POINT_ONLY'
 data.table(code=code,status=status,r=g('r_temporal'),SE=g('r_se'),SE_ok=se_ok,r1_test_ok=test_ok,
  score=g('free_gradient_max'),min_total_factor=g('free_min_total_factor'),near_boundary=g('free_near_covariance_boundary'),
  algorithm=g('free_algorithm'),failure=g('point_estimate_failure_reason',''),file=f)
})
x<-rbindlist(rows,fill=TRUE);print(x)
if(any(x$status%in%c('MISSING','FAIL_POINT')))stop('At least one example lacks a validated v8 point estimate; inspect diagnostics')
cat('All three examples have validated v8 point estimates. PASS_POINT_ONLY means the point estimate is retained but SE/test inference was unavailable.\n')
