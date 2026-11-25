source(file.path(Sys.getenv('PD_EXPANDED_CODE_ROOT'),'shared/section_paths.R'))
pd_require_compute()
pd_work_directory('02_pdv/secondary/survivor_restriction')
# Extend existing medication columns and disease statuses to the broader cohort.
# Every original participant must reproduce exactly before any fit is allowed.
suppressPackageStartupMessages(library(data.table))
S <- pd_source
z <- readRDS('cohort.rds'); a0 <- readRDS(pd_result_file('shared/intermediates/analysis_bundle.rds'))
eid <- z$cohort$eid; base <- z$cohort$BASELINE_PROTEIN_DATE
# Explicit joins avoid data.table's column-versus-variable ambiguity.
med <- fread('assessment_medication_fields.tsv',colClasses='character')
med_index <- match(eid,med$eid)
stopifnot(!anyNA(med_index))
med <- med[med_index];stopifnot(identical(med$eid,eid))
v <- as.matrix(med[,grep('^20003-0\\.',names(med),value=TRUE),with=FALSE])
M <- matrix(0,length(eid),ncol(a0$M),dimnames=list(eid,colnames(a0$M)))
coding <- sub('^med_','',grep('^med_',colnames(M),value=TRUE))
for(k in coding) M[,paste0('med_',k)] <- rowSums(matrix(v%in%k,nrow(v)))>0
known <- suppressWarnings(matrix(as.numeric(v),nrow(v)))>0
M[,'any_rare_medication'] <- rowSums(known & !matrix(v%in%coding,nrow(v)),na.rm=TRUE)>0
classes <- c('ACEi','ARB','CCB','beta_blocker','diuretic','other_antihypertensive')
map <- fread('self_report_drug_class_map.tsv',colClasses='character')
rx <- fread('antihypertensive_prescriptions.tsv',colClasses=list(character='eid'))
rx[,issue_date:=as.IDate(issue_date)]
rx_index <- match(rx$eid,eid)
stopifnot(!anyNA(rx_index))
rx[,baseline_date:=base[rx_index]]
valid <- !is.na(rx$issue_date)&rx$issue_date>=as.IDate('1900-01-01')&rx$issue_date<=as.IDate('2023-12-04')&!as.character(rx$issue_date)%in%c('1900-01-01','1901-01-01','1902-02-02','1903-03-03','2037-07-07')
for(k in classes){
 codes <- map[grepl(paste0('(^|;)',k,'(;|$)'),classes)]$coding
 self <- rowSums(matrix(v%in%codes,nrow(v)))>0
 gp <- eid%in%rx[valid & grepl(paste0('(^|;)',k,'(;|$)'),classes) & issue_date<=baseline_date & issue_date>=baseline_date-180]$eid
 M[,paste0('primary_',k)] <- as.numeric(self|gp)
}
map <- fread('target_medication_code_map.tsv',colClasses='character')
rx <- fread('target_prescriptions.tsv',colClasses=list(character='eid'));rx[,issue_date:=as.IDate(issue_date)];rx_index <- match(rx$eid,eid)
stopifnot(!anyNA(rx_index))
rx[,baseline_date:=base[rx_index]]
for(k in c('metformin','direct_renin_inhibitor')){
 codes <- map[grepl(paste0('(^|;)',k,'(;|$)'),classes)]$coding
 M[,k] <- as.numeric(rowSums(matrix(v%in%codes,nrow(v)))>0 | eid%in%rx[grepl(paste0('(^|;)',k,'(;|$)'),classes)&issue_date<=baseline_date&issue_date>=baseline_date-180]$eid)
}
M[,'RAAS'] <- as.numeric(M[,'primary_ACEi']>0|M[,'primary_ARB']>0)
med_differences <- colSums(M[z$A_rows,,drop=FALSE]!=a0$M)
fwrite(data.table(column=names(med_differences),n_different=med_differences),'medication_validation.tsv',sep='\t')
stopifnot(all(med_differences==0))
# Match the actual production prepare_traits.R route: target ICD only,
# with target diagnoses through day183 reassigned as prevalent. Related
# phecode diagnoses are NOT promoted to target prevalence in this route.
phenotype_validation <- list()
Y <- setNames(lapply(z$codes,function(cd){
 q <- fread(file.path(S,'intermediate/phenotypes/integrated_sample_records',cd,'integrated_sample_information.tsv'),select=c('eid','days_to_event'),colClasses=list(character='eid'))
 idx <- match(eid,q$eid);stopifnot(!anyNA(idx))
 days <- q$days_to_event[idx]
 prevalent <- !is.na(days)&days<=183
 out <- cbind(C0=as.integer(prevalent),C5=as.integer(prevalent|(!is.na(days)&days<=5*365.25)))
 stopifnot(all(out[,1]<=out[,2]))
 reference <- a0$Y[[cd]][,1:2,drop=FALSE]
 observed <- out[z$A_rows,,drop=FALSE]
 phenotype_validation[[cd]] <<- data.table(code=cd,C0_different=sum(observed[,1]!=reference[,1]),C5_different=sum(observed[,2]!=reference[,2]),C0_rebuilt=sum(observed[,1]),C0_reference=sum(reference[,1]),C5_rebuilt=sum(observed[,2]),C5_reference=sum(reference[,2]))
 out
}),z$codes)
fwrite(rbindlist(phenotype_validation),'phenotype_validation.tsv',sep='\t')
stopifnot(all(rbindlist(phenotype_validation)$C0_different==0),all(rbindlist(phenotype_validation)$C5_different==0))
gc()
a <- list(eid=eid,C=z$C,M=M,codes=z$codes,Y=Y)
saveRDS(c(z,list(inputs=a)), 'analysis_inputs.rds',compress=FALSE)
writeLines('PASS: original IDs, covariates, all medication columns and all125 baseline/5-year phenotypes reproduced exactly.','INPUTS_VALIDATED')
