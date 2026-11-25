#!/usr/bin/env Rscript
# Check the aggregate inputs used by the supplementary plots.
# These checks do not refit models or modify scientific estimates.
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE)
if(length(a)!=1L)stop('Supply the source_data directory.')
root <- normalizePath(a[1]);read <- function(section,name)fread(file.path(root,section,name))
close <- function(x,y)stopifnot(max(abs(x-y))<1e-10)
# Estimation robustness: reproduce ordinary weighted means and SE assumptions.
x <- read('s04','disease_estimates.tsv')[replicate==0]
s <- read('s04','S.tsv');stopifnot(nrow(x)==125L)
close(weighted.mean(x$primary,x$n_incident),s[method=='primary',estimate])
errors <- read('s04','SEdata.tsv')
close(sqrt(sum((x$n_incident/sum(x$n_incident)*x$SE_analytical)^2)),errors[type!='Disease',SE_analytical])
close(s[method=='primary',SE],errors[type!='Disease',SE_jackknife])
cat('PASS: robustness estimates and weighted-mean standard errors.\n')
# Matched environmental comparison and complete-case biomarker designs.
e <- read('s05','weighted_PDV_comparisons.tsv')[disease_set=='all_without_separation' & definition%in%c('smoking_alcohol_only','PM10')]
stopifnot(nrow(e)==2L,all(e$n_diseases==122L))
bio <- read('s05','biomarker_disease_summary.tsv')
stopifnot(nrow(bio)==18L,all(is.finite(bio$estimate)),all(bio$SE>=0))
cat('PASS: matched122-disease environment comparison; two biomarker designs.\n')
# Survival comparisons must use the SAME disease weights in both cohorts.
d <- read('s06','disease_comparison_jackknife.tsv');w <- read('s06','weighted_comparison_jackknife.tsv')[weights=='cohort_A_incident_counts']
stopifnot(nrow(d)==125L)
close(weighted.mean(d$PDV_A,d$n_incident_A),w$PDV_A)
close(weighted.mean(d$PDV_B,d$n_incident_A),w$PDV_B)
close(w$delta,w$PDV_B-w$PDV_A)
close(w$se_delta^2,w$se_A^2+w$se_B^2-2*w$cov_AB)
cat('PASS: common-weight paired survivor estimates and covariance.\n')
# Ranking comparison: both methods use the identical eligible disease set.
r <- read('s09','disease_summary.tsv');status <- read('s09','completion.tsv')
stopifnot(nrow(r)==118L*2L*2L,sum(status$complete)==118L,
 all(status$complete | grepl('^(Ineligible|Excluded)',status$eligibility)))
cat('PASS:118 matched ranking diseases and explicit exclusions.\n')
# Full training size must reproduce the primary clinical-comparison means.
fair <- read('s10','refitted_weighted_summary.tsv');size <- read('s10','training_size.tsv')
for(method_name in c('baseline','baseline_sparse','baseline_HYBRID'))
 close(fair[method==method_name,estimate],size[method==method_name & fraction==1,estimate])
stopifnot(setequal(size$fraction,c(.5,.75,1)))
cat('PASS: clinical learning-curve endpoint and complete training sizes.\n')
# Keep total clinical-inclusive and residual score calibration separated.
clinical <- read('s11','disease_results.tsv');residual <- read('s11','residual_disease_results.tsv')
stopifnot(nrow(clinical)==15L,nrow(residual)==10L,all(grepl('^Clinical_',clinical$method)),
 all(residual$method%in%c('PRS_Hybrid','PRS_Sparse')))
for(z in list(clinical,residual))close(z$R2_liability,z$R2_observed*z$liability_multiplier)
cat('PASS: PRS clinical-total and covariate-adjusted residual calibration.\n')
# Gaussian simulation error is in fractions: .0013 = .13 percentage point.
for(name in c('unimodal_gaussian_summary.tsv','bimodal_gaussian_summary.tsv')){
 z <- read('s13',name);stopifnot(all(z$n==1000L),max(abs(z$estimate-z$truth))<.00131)
}
cat('PASS: retained simulation means and replicate counts.\n')
# The temporal cross-evaluation first reproduced every original diagonal.
v <- read('s14','diagonal_replay_validation.tsv')
stopifnot(nrow(v)==114L,all(v$passed),max(v$max_diagonal_replay_error)<1e-8)
cat('PASS:114-disease temporal replay.\n')
