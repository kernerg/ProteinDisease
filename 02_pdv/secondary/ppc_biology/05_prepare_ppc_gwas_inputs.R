#!/usr/bin/env Rscript
# Prepare current natural PPC1-PPC10 GWAS phenotypes and the historical
# "full non-disease" covariate design.  This reproduces the design logic from
# protein_PCs/prepare_data_for_PPC_GWAS_extended.R without importing its old
# phenotype or covariate result files.
suppressPackageStartupMessages(library(data.table))
a<-commandArgs(TRUE);if(length(a)!=1)stop('Usage: Rscript 05_prepare_ppc_gwas_inputs.R config.R')
e<-new.env(parent=baseenv());sys.source(normalizePath(a[1]),envir=e);cfg<-as.list(e);source(file.path(cfg$ANNEX_DIR,'R','annex_helpers.R'));annex_compute_node()

pca_file<-file.path(cfg$INPUT_BUILD_ROOT,'02_natural_ppcs','PCA_normalized_unresidualized.rds')
for(f in c(pca_file,cfg$ANNEX_EXTENDED_COVARIATES,cfg$ANNEX_EXTENDED_COVARIATE_BLOCKS,cfg$ANNEX_EXTENDED_COVARIATE_QC))annex_need(f)
out<-file.path(cfg$ANNEX_PPC_GWAS_ROOT,'inputs');if(dir.exists(out))annex_stop('Refusing to overwrite: ',out);dir.create(out,recursive=TRUE)

pca<-readRDS(pca_file);scores<-as.matrix(pca$scores[,1:10,drop=FALSE]);colnames(scores)<-paste0('PPC',1:10);ids<-rownames(scores);if(is.null(ids)||anyDuplicated(ids))stop('Invalid PPC IDs')
ph<-data.table(FID=ids,IID=ids);ph<-cbind(ph,as.data.table(scores));fwrite(ph,file.path(out,'PPC1_PPC10.pheno.tsv'),sep='\t')

cov<-fread(cfg$ANNEX_EXTENDED_COVARIATES);if(!'eid'%in%names(cov))setnames(cov,1,'eid');cov[,eid:=as.character(eid)];cov<-unique(cov,by='eid');blocks<-fread(cfg$ANNEX_EXTENDED_COVARIATE_BLOCKS);qc<-fread(cfg$ANNEX_EXTENDED_COVARIATE_QC)
demographic<-c('SEX','AGE','BMI','SMOKING_STATUS','ALCOHOL_DRINKER_STATUS');genetic<-paste0('GENETIC_PC',1:20)
newvars<-blocks[block%in%c('sampling_context','blood_cells','serum_biomarkers'),variable]
good<-qc[is.finite(missing_fraction)&missing_fraction<=0.10&n_unique>1,variable]
vars<-unique(c(intersect(c(demographic,genetic),names(cov)),intersect(newvars,good)))
vars<-setdiff(vars,c('ASSESSMENT_MONTH_DERIVED','BLOOD_DRAW_HOUR',paste0('BLOOD_PC',1:5)))
cov<-cov[data.table(eid=ids),on='eid'];if(!identical(cov$eid,ids))stop('Covariate/PPC alignment failed');d<-cov[,c('eid',vars),with=FALSE]
is_cat<-function(x)is.character(x)||is.factor(x)||uniqueN(x,na.rm=TRUE)<=30L
catv<-contv<-character();for(v in vars){x<-d[[v]];if(is_cat(x)){catv<-c(catv,v);x<-as.character(x);x[is.na(x)|!nzchar(trimws(x))]<-'Missing';d[,(v):=factor(x)]}else{contv<-c(contv,v);x<-suppressWarnings(as.numeric(x));med<-median(x[is.finite(x)],na.rm=TRUE);if(!is.finite(med))med<-0;x[!is.finite(x)]<-med;d[,(v):=x]}}
if('AGE'%in%contv){ac<-d$AGE-mean(d$AGE);d[,AGE2:=ac^2];contv<-c(contv,'AGE2')}
terms<-c(contv,paste0('factor(`',catv,'`)'));C<-model.matrix(as.formula(paste('~',paste(terms,collapse=' + '))),data=d);C<-C[,colnames(C)!='(Intercept)',drop=FALSE]
s<-apply(C,2,sd);C<-C[,is.finite(s)&s>0,drop=FALSE];q<-qr(C);C<-C[,q$pivot[seq_len(q$rank)],drop=FALSE];C<-scale(C);C<-as.matrix(C);storage.mode(C)<-'double';colnames(C)<-make.names(colnames(C),unique=TRUE)
q<-qr(C,tol=1e-10);C<-C[,q$pivot[seq_len(q$rank)],drop=FALSE]
remove_high_vif<-function(X,max_vif=20){repeat{if(ncol(X)<=1)break;R<-crossprod(X)/(nrow(X)-1);R<-(R+t(R))/2;Ri<-tryCatch(solve(R),error=function(e)NULL);if(is.null(Ri)){q<-qr(X,tol=1e-8);if(q$rank<ncol(X)){X<-X[,-q$pivot[q$rank+1L],drop=FALSE];next};stop('Singular GWAS covariate matrix')};v<-diag(Ri);w<-which.max(v);if(is.finite(v[w])&&v[w]<=max_vif)break;message('Dropping high-VIF covariate: ',colnames(X)[w],' VIF=',signif(v[w],5));X<-X[,-w,drop=FALSE]};X}
C<-remove_high_vif(C,20);if(any(!is.finite(C)))stop('Non-finite GWAS design')
co<-data.table(FID=ids,IID=ids);co<-cbind(co,as.data.table(C));fwrite(co,file.path(out,'full_non_disease_covariates.tsv'),sep='\t');writeLines(colnames(C),file.path(out,'full_non_disease_covariate_names.txt'))
fwrite(data.table(raw_variable=vars,n_raw_variables=length(vars),n_design_columns=ncol(C)),file.path(out,'design_summary.tsv'),sep='\t')
fwrite(data.table(file=c(pca_file,cfg$ANNEX_EXTENDED_COVARIATES,cfg$ANNEX_EXTENDED_COVARIATE_BLOCKS,cfg$ANNEX_EXTENDED_COVARIATE_QC),md5=unname(tools::md5sum(c(pca_file,cfg$ANNEX_EXTENDED_COVARIATES,cfg$ANNEX_EXTENDED_COVARIATE_BLOCKS,cfg$ANNEX_EXTENDED_COVARIATE_QC)))),file.path(out,'input_hashes.tsv'),sep='\t')
writeLines('complete',file.path(out,'COMPLETE'));message('GWAS inputs: N=',length(ids),'; adjusted design columns=',ncol(C))
