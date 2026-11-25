source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'shared/section_paths.R'))
pd_require_compute()
pd_load_primary()
pd_work_directory('02_pdv/secondary/baseline_biomarker_adjustment')
# Extract baseline biomarkers; do not replace diagnoses or impute measurements.
suppressPackageStartupMessages(library(data.table))
stopifnot(nzchar(Sys.getenv('SLURM_JOB_ID')))
S <- pd_source
source_file <- pd_source_file('raw/ukb/biomarkers/ukb31063.biomarkers.tsv.bgz')
a <- inputs()
lab <- fread(cmd=paste('gzip -dc',shQuote(source_file)),select=c('eid','30750-0.0','30700-0.0'),colClasses=list(character='eid'))
stopifnot(!anyDuplicated(lab$eid))
idx <- match(as.character(a$eid),lab$eid);stopifnot(!anyNA(idx))
hba1c <- as.numeric(lab[['30750-0.0']][idx])
creatinine_umol <- as.numeric(lab[['30700-0.0']][idx]);rm(lab);gc()
covfile <- file.path(S,'raw/ukb/covariates/ukb31063.covars.with_genetic_pcs.labs_alcohol.blood_pcs.tsv.gz')
cov <- fread(cmd=paste('gzip -dc',shQuote(covfile)),select=c('eid','SEX','AGE'),colClasses=list(character='eid'))
idx <- match(as.character(a$eid),cov$eid);stopifnot(!anyNA(idx))
sex <- as.integer(cov$SEX[idx]);age <- as.numeric(cov$AGE[idx])
stopifnot(all(sex%in%0:1),max(abs(age-a$C[,'AGE']))<1e-10,all(age>=18))
# UKB sex coding0=female,1=male. Serum creatinine is exported in umol/L.
# 2021 CKD-EPI creatinine equation; NIDDK documentation, accessed23Nov2026.
if('SEX1'%in%colnames(a$C))stopifnot(all(sex==a$C[,'SEX1']))
creatinine_mgdl <- creatinine_umol/88.4
creatinine_mgdl[!is.finite(creatinine_mgdl)|creatinine_mgdl<=0] <- NA_real_
female <- sex==0L;kappa <- ifelse(female,.7,.9);alpha <- ifelse(female,-.241,-.302)
egfr <- 142*pmin(creatinine_mgdl/kappa,1)^alpha*pmax(creatinine_mgdl/kappa,1)^(-1.2)*.9938^age*ifelse(female,1.012,1)
egfr[!is.finite(creatinine_umol)|creatinine_umol<=0] <- NA_real_
values <- list(E11=hba1c,N18=egfr)
biomarkers <- lapply(names(values),function(cd){
 v<-values[[cd]];valid<-is.finite(v)&v>0
 stopifnot(sum(valid)>0)
 # Knots are determined without outcome information and frozen across shared
 # jackknife deletions, while all model coefficients are re-estimated.
 basis <- splines::ns(v[valid],df=3)
 list(code=cd,value=v,valid=valid,knots=attr(basis,'knots'),Boundary.knots=attr(basis,'Boundary.knots'))
});names(biomarkers)<-names(values)
saveRDS(list(eid=a$eid,biomarkers=biomarkers,source_file=source_file,sex_coding='0=female;1=male'), 'biomarkers.rds',compress=FALSE)
summary<-rbindlist(lapply(biomarkers,function(z){
 raw<-a$Y[[z$code]];v<-z$value[z$valid]
 data.table(code=z$code,biomarker=if(z$code=='E11')'HbA1c_mmol_per_mol' else 'eGFRcr_mL_per_min_per_1.73m2',N_original=length(z$value),N_complete=sum(z$valid),N_missing=sum(!z$valid),n_prevalent=sum(raw[z$valid,1]),n_incident=sum(raw[z$valid,3]-raw[z$valid,1]),min=min(v),q01=quantile(v,.01),median=median(v),q99=quantile(v,.99),max=max(v))
}))
fwrite(summary,'biomarker_cohort_summary.tsv',sep='\t')
writeLines(c('Primary comparison uses observed baseline biomarker values; no imputation, no outcome reclassification.',
'Identical participants before/after adjustment within each disease; separate complete-case cohorts for E11 and N18.',
'Primary covariates and selected targeted medications retained. All proteins, phenotypes and liability calibration use each matched design.',
'Added biomarker modeled either linearly or with a natural spline of3degrees of freedom; spline knots fixed across deletions.',
'Total-liability protein share= residual PDV/(1+variance of baseline threshold index); same model-based convention as environmental sensitivity.',
'This is model-based rescaling, not an independently identified joint latent decomposition.',
'eGFRcr=142*min(Scr/kappa,1)^alpha*max(Scr/kappa,1)^(-1.2)*0.9938^age*1.012(if female),Scrmg/dL=umol/L/88.4.',
'https://www.niddk.nih.gov/research-funding/research-programs/kidney-clinical-research-epidemiology/laboratory/glomerular-filtration-rate-equations/adults',
'UKB baseline fields30750-0.0(HbA1c,mmol/mol),30700-0.0(creatinine,umol/L).'),'PROVENANCE.txt')
writeLines('PASS aligned baseline biomarkers and matched-cohort definitions.','INPUTS_COMPLETE')
print(summary)
