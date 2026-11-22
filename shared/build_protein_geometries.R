# Build only the six repeated no-target-medication geometries. All comparisons
# still use disease-specific observed outcomes, calibration and REML estimates.
suppressPackageStartupMessages(library(data.table))
args<-commandArgs(TRUE);stopifnot(length(args)==2L)
e<-new.env();sys.source(args[1],e);s<-e$settings
source(s$shared_helpers);load_backend(s)
source(file.path(dirname(normalizePath(args[2])),'helpers.R'))
ee<-new.env();sys.source(args[2],ee);environment_settings<-ee$settings
a<-readRDS(s$analysis_bundle);m<-fread(s$medication_members,data.table=FALSE)
representative<-NULL
for(code in a$codes){d<-expanded_design(a,m,code);if(!any(grepl('^target_',colnames(d$C)))){representative<-d;break}}
stopifnot(!is.null(representative))
C<-representative$C
out<-s$geometry_cache_directory
stopifnot(!is.null(out))
dir.create(out,showWarnings=FALSE)
X<-readRDS(a$d$files$canonical_X);F<-X[a$d$canonical_row_index,,drop=FALSE]/sqrt(a$d$full_kernel_denominator);rm(X);gc()
groups<-c(list(full=character()),exposure_groups(C))
designs<-setNames(lapply(groups,function(omit)C[,setdiff(colnames(C),omit),drop=FALSE]),paste0('imputed_',names(groups)))
env<-readRDS(environment_settings$environment_design)
stopifnot(identical(env$eid,as.character(a$eid)))
for(definition in c('PM10','PM25'))designs[[paste0('environment_',definition)]]<-environment_design(C,env$E,definition)
checks<-list();set.seed(20261118)
for(name in names(designs)) {
 dest<-file.path(out,paste0(name,'.rds'));if(file.exists(dest))next
 covariates<-designs[[name]];g<-geometry(F,covariates)
 # Verify that the spectral representation applies the same residualized
 # protein kernel as the original features to independent test vectors.
 v<-matrix(rnorm(nrow(F)*3L),ncol=3L)
 expected<-qr.resid(g$qrC,F%*%crossprod(F,qr.resid(g$qrC,v)))
 recovered<-g$U%*%(g$lambda*crossprod(g$U,v))
 error<-max(abs(expected-recovered))/max(1,max(abs(expected)))
 orthogonality<-max(abs(crossprod(g$U)-diag(length(g$lambda))))
 projection<-max(abs(sweep(crossprod(covariates,g$U),1,sqrt(colSums(covariates^2)),'/')))
 stopifnot(error<1e-6,orthogonality<1e-6,projection<1e-6)
 source<-file.info(a$d$files$canonical_X)
 cached<-list(geometry=g,covariates=covariates,eid=as.character(a$eid),protein_rows=a$d$canonical_row_index,
  denominator=a$d$full_kernel_denominator,protein_file=normalizePath(a$d$files$canonical_X),
  source_bytes=source$size,source_modified=as.numeric(source$mtime),
  geometry_function=paste(deparse(body(geometry)),collapse='\n'),validated=TRUE)
 saveRDS(cached,paste0(dest,'.tmp'),compress=FALSE);stopifnot(file.rename(paste0(dest,'.tmp'),dest))
 checks[[name]]<-data.table(design=name,relative_kernel_error=error,orthogonality_error=orthogonality,projection_error=projection)
 rm(g,cached,expected,recovered);gc();message('Validated geometry: ',name)
}
if(length(checks))fwrite(rbindlist(checks),file.path(out,'validation.tsv'),sep='\t')
