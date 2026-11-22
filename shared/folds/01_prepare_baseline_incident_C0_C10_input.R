#!/usr/bin/env Rscript
# CANONICAL PREDICTION INPUT: cumulative (C0,C10), target D0_10=C10-C0.
suppressPackageStartupMessages(library(data.table))
a<-commandArgs(TRUE)
if(length(a)!=2L)stop("Usage: Rscript paper/04_prediction/primary/01_prepare_baseline_incident_C0_C10_input.R config.R CODE")
config<-normalizePath(a[1])
code<-a[2]
e<-new.env(parent=baseenv())
sys.source(config,e)
cfg<-as.list(e)
this<-sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])
root<-Sys.getenv("CANONICAL_PAPER_ROOT")
source(file.path(root,"core", "input","baseline_incident_C0_C10_data.R"))
 source(file.path(dirname(normalizePath(this)),"expanded_loader.R"))
d<-load_baseline_incident_C0_C10_data(cfg,code,load_proteome=FALSE)
z <- data.table(scale=NA_real_)
out<-list(code=code,eid=d$eid,Y_cumulative=d$Y_cumulative,D0_10=d$D0_10,C=d$C,fold=d$fold,
          canonical_row_index=d$canonical_row_index,protein_names=NULL,P=d$P,kernel_denominator=d$full_kernel_denominator,
          raw_trace_mean=d$raw_trace_mean,liability_scale=as.numeric(z$scale[1]),liability_scale_row=as.data.frame(z),
          canonical_X=d$files$canonical_X,
          pdv_unbounded_summary=file.path(cfg$PDV_BIVARIATE_UNBOUNDED_ROOT,"model_fits",code,"bivariate_interval_basis_k00","summary.tsv"),
          representation="input_C0_C10__fitted_target_C0_and_C10minusC0",
          metadata=list(n=length(d$eid),n_prevalent=sum(d$Y_cumulative[,"C0"]),n_incident=sum(d$D0_10),
                        n_folds=length(unique(d$fold)),fold_seed=cfg$PREDICTION_FOLD_SEED,
                        ordinary_fixed_effects=colnames(d$C),
                        estimator="hybrid_topK_fixed__remainder_bivariate_unbounded_lowrank_REML_C0_C10minusC0"))
pdv <- fread(file.path("02_pdv/primary/disease_fits",paste0(code,"_00.tsv")))
p <- mean(d$D0_10)
v <- mean(qr.resid(qr(d$C),d$D0_10)^2)
out$liability_scale <- pdv$full_factor*v
out$liability_scale_row <- NULL
out$pdv_unbounded_summary <- file.path(cfg$PREDICTION_HYBRID_PRIMARY_ROOT,"model_inputs",code,"expanded_pdv.tsv")
dir.create(dirname(out$pdv_unbounded_summary),recursive=TRUE,showWarnings=FALSE)
fwrite(data.table(PDV_liability=pdv$PDV,PDV_observed=pdv$PDV/out$liability_scale),out$pdv_unbounded_summary,sep="\t")
outdir<-file.path(cfg$PREDICTION_HYBRID_PRIMARY_ROOT,"model_inputs",code)
dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
saveRDS(out,file.path(outdir,"baseline_incident_C0_C10.rds"),compress=FALSE)
message("Prepared canonical hybrid prediction input: ",code,"; N=",length(d$eid),"; incident=",sum(d$D0_10),"; P=",d$P)
