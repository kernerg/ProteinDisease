#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table));a<-commandArgs(TRUE);if(length(a)!=1L)stop("Usage: Rscript ... config.R")
e<-new.env(parent=baseenv());sys.source(normalizePath(a[1]),e);cfg<-as.list(e)
fit_root <- file.path(cfg$PREDICTION_HYBRID_PRIMARY_ROOT, "fits")
if (!dir.exists(fit_root)) stop("Hybrid prediction fit directory not found: ", fit_root)
codes <- basename(list.dirs(fit_root, recursive=FALSE, full.names=TRUE))
codes <- codes[grepl("^[A-Z][0-9]{2}$", codes)]
ans <- list()
for(code in codes){f<-file.path(cfg$PREDICTION_HYBRID_PRIMARY_ROOT,"fits",code,"summary.tsv");if(file.exists(f)){z<-fread(f);ans[[code]]<-z}}
if(!length(ans))stop("No hybrid prediction results found")
out<-rbindlist(ans,fill=TRUE);od<-file.path(cfg$PREDICTION_HYBRID_PRIMARY_ROOT,"collection");dir.create(od,recursive=TRUE,showWarnings=FALSE);fwrite(out,file.path(od,"prediction_hybrid_topK_fixed_remainder_unbounded.tsv"),sep="\t")
message("Collected hybrid prediction: ",uniqueN(out$code)," diseases")
