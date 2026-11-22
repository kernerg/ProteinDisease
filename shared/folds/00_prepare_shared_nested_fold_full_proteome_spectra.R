#!/usr/bin/env Rscript
# Ensure the phenotype-independent full-proteome spectra required by nested
# prediction k=0 fits exist in the canonical shared SourceData cache.
# Localization already provides full-sample, 80% training and 20% held-out
# spectra. Prediction adds the ten unique 60% training subsets obtained by
# excluding two labels from the same canonical five-fold map.
suppressPackageStartupMessages(library(data.table))
a<-commandArgs(TRUE);if(length(a)!=1L)stop("Usage: Rscript paper/04_prediction/primary/00_prepare_shared_nested_fold_full_proteome_spectra.R config.R")
config<-normalizePath(a[1]);e<-new.env(parent=baseenv());sys.source(config,e);cfg<-as.list(e)
this<-sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1]);root<-Sys.getenv("CANONICAL_PAPER_ROOT")
source(file.path(root,"core", "input","baseline_incident_C0_C10_data.R")); source(file.path(dirname(normalizePath(this)),"expanded_loader.R"));source(file.path(root,"core", "model","lowrank_multivariate_reml.R"));source(file.path(root,"core", "model","unbounded_lowrank_reml.R"));source(file.path(root,"core", "model","bivariate_unbounded_lowrank_reml_feature_blup.R"))
if(is.null(cfg$SHARED_FULL_PROTEOME_FOLD_SPECTRA_ROOT))stop("config missing SHARED_FULL_PROTEOME_FOLD_SPECTRA_ROOT")
outdir<-cfg$SHARED_FULL_PROTEOME_FOLD_SPECTRA_ROOT;dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
codes<-Sys.getenv("EXPANDED_DISEASE");codes<-codes[nzchar(codes)&grepl("^[A-Z][0-9][0-9]$",codes)];if(!length(codes))stop("No disease code available")
d<-load_baseline_incident_C0_C10_data(cfg,codes[1],load_proteome=TRUE);X<-d$X;C<-d$C;fold<-as.integer(d$fold);P<-ncol(X);folds<-sort(unique(fold))
if(length(folds)!=5L)stop("Expected five shared folds")
comb<-combn(folds,2L,simplify=FALSE)
valid<-function(f,idx){
 if(!file.exists(f))return(FALSE);sp<-tryCatch(readRDS(f),error=function(e)NULL);if(is.null(sp)||is.null(sp$V)||is.null(sp$s))return(FALSE)
 if(nrow(sp$V)!=P||ncol(sp$V)!=length(sp$s))return(FALSE)
 if(!is.null(sp$eid)&&!identical(as.character(sp$eid),as.character(d$eid[idx])))return(FALSE)
 if(!is.null(sp$fixed_rank)&&as.integer(sp$fixed_rank)!=qr(C[idx,,drop=FALSE])$rank)return(FALSE)
 TRUE
}
for(ex in comb){
 idx<-which(!fold%in%ex);f<-file.path(outdir,paste0("training60_excluded_folds",paste(ex,collapse="_"),".rds"))
 if(valid(f,idx)){message("Reusing shared 60% full-proteome spectrum: ",basename(f));next}
 message("Building shared 60% full-proteome spectrum: excluded folds ",paste(ex,collapse=","))
 qrC<-qr(C[idx,,drop=FALSE]);sp<-bivariate_unbounded_feature_spectrum(X[idx,,drop=FALSE],qrC,denominator=P)
 sp$Xr<-NULL;sp$idx<-as.integer(idx);sp$eid<-as.character(d$eid[idx]);sp$fixed_rank<-as.integer(qrC$rank);sp$n_eff<-as.integer(length(idx)-qrC$rank)
 sp$shared_geometry_role<-"prediction_inner_k0_full_proteome_training60";sp$excluded_folds<-as.integer(ex)
 tmp<-paste0(f,".tmp.",Sys.getpid());saveRDS(sp,tmp,compress=FALSE);if(!file.rename(tmp,f)){unlink(tmp);stop("Failed to save ",f)}
}
saveRDS(list(object_type="shared_full_proteome_nested_fold_spectral_geometry",format_version=1L,folds=folds,
             added_for="prediction nested k=0 inner fits",files=vapply(comb,function(ex)paste0("training60_excluded_folds",paste(ex,collapse="_"),".rds"),character(1))),
        file.path(outdir,"prediction_nested_training60_manifest.rds"))
message("Shared prediction k=0 nested-fold spectra ready: ",outdir)
