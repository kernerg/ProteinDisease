#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(scales)})
args <- commandArgs(trailingOnly=TRUE)
if (length(args)<1L || length(args)>2L) stop("Usage: Rscript 04_plot_results.R config.R [pilot|full]")
config_file <- normalizePath(args[1]); design <- if(length(args)==2L)tolower(args[2]) else "full"
this_file <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1]); here <- dirname(normalizePath(this_file))
source(file.path(here, "..", "..", "shared", "simulation_helpers.R")); cfg <- sim_read_config(config_file)
root <- file.path(cfg$SIMULATION_PDV_AGE_R2_ROOT,design)
sumfile <- file.path(root,"summary","age_liability_transform_summary.tsv")
if(!file.exists(sumfile)) stop("Missing summary: ",sumfile,"\nRun 76_simulations_age_r2_collect ",design)
S <- fread(sumfile); setorder(S,age_r2_true,liability_transform)
fdir <- file.path(root,"figures"); dir.create(fdir,recursive=TRUE,showWarnings=FALSE)
S[, transform_label := fifelse(liability_transform=="age_aware","Age-aware liability transformation","Age-invariant liability transformation")]
p <- ggplot(S,aes(x=age_r2_true,y=mean_estimate,group=transform_label,linetype=transform_label,shape=transform_label))+
  geom_hline(yintercept=unique(S$pdv_true)[1],linetype="dashed",linewidth=.5)+
  geom_errorbar(aes(ymin=ci95_mean_lower,ymax=ci95_mean_upper),width=.008,linewidth=.65)+
  geom_line(linewidth=.75)+geom_point(size=2.4)+
  scale_x_continuous(labels=label_percent(accuracy=1))+
  scale_y_continuous(labels=label_percent(accuracy=1))+
  labs(x="Liability variance explained by age",y="Estimated 0–10y PDV",linetype=NULL,shape=NULL)+
  theme_classic(base_size=12)+theme(legend.position="top")
ggsave(file.path(fdir,"PDV_recovery_age_aware_vs_age_invariant.pdf"),p,width=6.8,height=4.9,device=cairo_pdf,bg="white")
ggsave(file.path(fdir,"PDV_recovery_age_aware_vs_age_invariant.png"),p,width=6.8,height=4.9,dpi=350,bg="white")
fwrite(S,file.path(fdir,"age_liability_transform_display.tsv"),sep="\t")
message("Age-liability transformation comparison written to ",fdir)
