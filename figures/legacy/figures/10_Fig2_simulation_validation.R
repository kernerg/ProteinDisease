#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

args <- commandArgs(trailingOnly=FALSE)
this <- sub("^--file=", "", args[grep("^--file=", args)])
HERE <- dirname(normalizePath(this))
MROOT <- normalizePath(file.path(HERE,".."))
Sys.setenv(MANUSCRIPT_PACKAGE_ROOT=MROOT)
source(file.path(MROOT,"R","manuscript_config.R"))
source(file.path(MROOT,"R","manuscript_helpers.R"))
source(file.path(MROOT,"R","main_figure_style.R"))

dir.create(FIGURE_DIR,recursive=TRUE,showWarnings=FALSE)
dir.create(TABLE_DIR,recursive=TRUE,showWarnings=FALSE)

sim_root <- cfg$SIMULATION_PDV_RP_ROOT
infile <- file.path(sim_root,"full","summary","pdv_estimator_validation_results.tsv")
if (!file.exists(infile)) {
  stop("Missing canonical full PDV-estimator simulation collection: ", infile,
       "\nRun: bash run_pipeline_step_by_step.sh 70_simulations_collect full")
}

d <- fread(infile)

# FIG2_ESTIMATOR_NAME_COMPATIBILITY
# Preserve recorded names; normalize aliases only in plotting memory.
d[, estimator_recorded := as.character(estimator)]
estimator_aliases <- c(
  bivariate_unbounded_lowrank_REML_C0_C10minusC0 = "modelD_bivariate",
  trivariate_unbounded_lowrank_REML_C0_C5minusC0_C10minusC5 = "modelD_trivariate"
)
for (old_name in names(estimator_aliases)) {
  d[estimator_recorded == old_name,
    estimator := unname(estimator_aliases[[old_name]])]
}

# Report null-PDV coverage before filtering failed/nonfinite estimates.
print(d[family == "pdv_age_linear" &
        estimand == "PDV_0to10" &
        is.finite(true_value) & abs(true_value) < 1e-12,
        .(n_rows = .N,
          n_usable = sum(fit_ok %in% TRUE & is.finite(estimate))),
        by = .(estimator_recorded, estimator)])

need <- c("family","estimator","estimand","estimate","fit_ok","true_value",
          "architecture","pdv_early","pdv_late","scenario_id","replicate_id")
miss <- setdiff(need,names(d))
if (length(miss)) stop("Simulation table lacks columns: ",paste(miss,collapse=", "))
d <- d[as.logical(fit_ok) & is.finite(estimate)]

# Color-blind-friendly Okabe-Ito colors used by the simulation figures.
col_blue   <- "#0072B2"
col_green  <- "#009E73"
col_orange <- "#D55E00"

# Helper: mean, replicate variability, and Monte Carlo CI for the mean.
summarize_sim <- function(D, by_cols) {
  D[, {
    n <- .N
    m <- mean(estimate)
    s <- if (n > 1L) sd(estimate) else NA_real_
    se <- if (n > 1L) s / sqrt(n) else NA_real_
    tcrit <- if (n > 1L) qt(.975, df=n-1L) else NA_real_
    lo <- if (n > 1L) m - tcrit * se else NA_real_
    hi <- if (n > 1L) m + tcrit * se else NA_real_
    tv <- unique(true_value)[1]
    tbias <- if (n > 1L && is.finite(se) && se > 0) (m-tv)/se else NA_real_
    pbias <- if (is.finite(tbias)) 2*pt(abs(tbias),df=n-1L,lower.tail=FALSE) else NA_real_
    list(
      mean_estimate=m,
      mean_bias=m-tv,
      sd_estimate=s,
      mcse_mean=se,
      mean_ci_low=lo,
      mean_ci_high=hi,
      truth_in_mean_ci=isTRUE(is.finite(lo) && tv >= lo && tv <= hi),
      p_mean_bias=pbias,
      q025=as.numeric(quantile(estimate,.025,names=FALSE,na.rm=TRUE)),
      q975=as.numeric(quantile(estimate,.975,names=FALSE,na.rm=TRUE)),
      n_settings=uniqueN(scenario_id),
      n_replicates=n
    )
  }, by=by_cols]
}

# -----------------------------------------------------------------------------
# a | PDV recovery.
#
# Bars show 95% Monte Carlo confidence intervals for mean estimates.
# Horizontal estimator offsets are for visibility only.
# -----------------------------------------------------------------------------
if (!"univariate_constraint" %in% names(d)) {
  stop(
    "PDV simulation table predates the unconstrained-univariate rerun. ",
    "Run 70_simulations_rerun_univariate_unconstrained full and then ",
    "70_simulations_collect full."
  )
}

A0 <- d[
  family=="pdv_age_linear" & estimand=="PDV_0to10" &
  architecture=="kernel_dense" &
  estimator %in% c(
    "modelD_bivariate",
    "modelD_trivariate",
    "univariate_prevalent_excluded"
  ) &
  (
    estimator!="univariate_prevalent_excluded" |
    (
      !is.na(univariate_constraint) &
      univariate_constraint=="unconstrained_total_covariance_pd"
    )
  )
]

if (!nrow(A0)) stop("No primary PDV simulation rows found in ",infile)
# Include null simulations explicitly; never silently omit a missing campaign.
null_estimators <- c("modelD_bivariate","modelD_trivariate","univariate_prevalent_excluded")
null_missing <- setdiff(null_estimators,A0[is.finite(true_value) & abs(true_value)<1e-12,
                                          unique(estimator)])
if (length(null_missing)) stop("Missing usable true-PDV=0 results for: ",
  paste(null_missing,collapse=", "),"\nCollect the completed full/null PDV simulations first.")

if (!nrow(A0[estimator=="univariate_prevalent_excluded"])) {
  stop(
    "No unconstrained baseline-disease-free univariate PDV rows found. ",
    "Run 70_simulations_rerun_univariate_unconstrained full and then ",
    "70_simulations_collect full."
  )
}

A <- summarize_sim(A0, c("true_value","estimator"))

est_levels <- c("univariate_prevalent_excluded","modelD_bivariate","modelD_trivariate")
est_labels <- c(
  modelD_trivariate="Trivariate REML",
  modelD_bivariate="Bivariate REML",
  univariate_prevalent_excluded="Univariate REML without prevalent cases"
)
A[,estimator:=factor(estimator,levels=est_levels,labels=unname(est_labels[est_levels]))]
setorder(A,true_value,estimator)

sim_cols <- c(
  "Trivariate REML"=col_green,
  "Bivariate REML"=col_blue,
  "Univariate REML without prevalent cases"=col_orange
)
sim_shapes <- c(
  "Trivariate REML"=17,
  "Bivariate REML"=16,
  "Univariate REML without prevalent cases"=15
)

A_tri <- A[estimator=="Trivariate REML"]
A_biv <- A[estimator=="Bivariate REML"]
A_uni <- A[estimator=="Univariate REML without prevalent cases"]

# Visible range includes every Monte Carlo mean-CI endpoint.
ylo_A <- min(c(0,A$mean_ci_low),na.rm=TRUE)
yhi_A <- max(c(.55,A$mean_ci_high),na.rm=TRUE)
y_pad_A <- .025 * (yhi_A-ylo_A)

pA <- ggplot()+
  geom_abline(slope=1,intercept=0,linetype="dashed",linewidth=.48,color="grey58")+
  geom_errorbar(data=A,
    aes(x=true_value,ymin=mean_ci_low,ymax=mean_ci_high,color=estimator,group=estimator),
    width=.007,linewidth=.95,position=position_dodge(width=.024),na.rm=TRUE)+
  scale_color_manual(values=sim_cols,drop=FALSE)+
  scale_x_continuous(labels=label_percent(accuracy=1),breaks=sort(unique(A$true_value)),
                     limits=range(A$true_value,na.rm=TRUE)+c(-.025,.025),expand=expansion(mult=0))+
  scale_y_continuous(labels=label_percent(accuracy=1),
                     limits=c(ylo_A-y_pad_A,yhi_A+y_pad_A),
                     expand=expansion(mult=0))+
  labs(x="True PDV",y="Estimated PDV",color=NULL)+
  main_figure_theme(base_size=12.0)+
  guides(color=guide_legend(override.aes=list(alpha=1)))+
  theme(
    legend.position="inside",
    legend.position.inside=c(.025,.975),
    legend.justification=c(0,1),
    legend.direction="vertical",
    legend.box.just="left",
    legend.background=element_rect(fill=scales::alpha("white",.90),color=NA),
    legend.margin=margin(2,4,2,3),
    legend.text=element_text(size=9.2),
    legend.key.height=grid::unit(.37,"cm"),
    legend.spacing.y=grid::unit(.02,"cm"),
    plot.margin=margin(4,5,4,5)
  )
pA <- main_panel_tag(pA,"a")

# FIG2_NULL_AND_AGE_SENSITIVITY_V1
# Panel a comprises an overview and an age-sensitivity view. These are distinct
# experiments: do not pool their replicates or equate a change of liability
# transformation with a change of REML estimator.
# FIG2B_RESIDUAL_VARIANCE_NORMALIZATION
# Completed independent full-size validation: age-aware and age-unaware transforms
# share the exact same observed-scale REML fit within every replicate.
age_infile <- file.path(RESULTS_ROOT,"Simulation","primary",
  "liability_normalization_validation","full","replicates.tsv")
NORM <- fread(age_infile)
# Preserve the fitted K/p ascertainment adjustment; change only variance normalization.
NORM[,new:=old*(Vp+Ve)/(p*(1-p))]
NORM[,normalization_version:="adjusted_observed_variance_v1"]
stopifnot(nrow(NORM)==500L,all(NORM$fit_ok),all(NORM$N==30000L),
          all(NORM$P==1000L),all(NORM$truth==.2),
          all(NORM[, .N, by=age_r2]$N==100L),
          all(is.finite(NORM$age_unaware)),all(is.finite(NORM$new)))
NORM_LONG <- melt(NORM,id.vars=c("age_r2","replicate","truth"),
  measure.vars=c("new","age_unaware"),variable.name="liability_transform",value.name="estimate")
AGE <- NORM_LONG[,.(pdv_true=unique(truth),n_valid=.N,n_replicates=.N,
  mean_estimate=mean(estimate),mcse_mean=sd(estimate)/sqrt(.N),
  ci95_mean_lower=mean(estimate)-qt(.975,.N-1L)*sd(estimate)/sqrt(.N),
  ci95_mean_upper=mean(estimate)+qt(.975,.N-1L)*sd(estimate)/sqrt(.N)),
  by=.(age_r2_true=age_r2,liability_transform)]
AGE[,transform_label:=factor(liability_transform,levels=c("new","age_unaware"),
  labels=c("Transformation accounting for fixed-effect covariates","Transformation not accounting for fixed-effect covariates"))]
AGE[,pdv_label:=paste0("Generating PDV = ",scales::percent(pdv_true,accuracy=1))]
AGE_TRUTH <- unique(AGE[,.(pdv_label,pdv_true)])
AGE_COLS <- c("Transformation accounting for fixed-effect covariates"=col_blue,
             "Transformation not accounting for fixed-effect covariates"="#666666")
fwrite(AGE,file.path(TABLE_DIR,"Fig2b_age_normalization_validation.tsv"),sep="\t")
fwrite(NORM,file.path(TABLE_DIR,"Fig2b_age_normalization_replicates.tsv"),sep="\t")
writeLines("b, Mean estimated 0-10-year conditional liability-scale PDV from the same bivariate REML fits using the corrected age-aware transformation (blue) or the conventional age-unaware transformation (gray). Generating PDV is 20%; age explains 1%, 5%, 10%, 20% or 40% of total liability variance. Each setting contains 100 replicates with 30,000 individuals and 1,000 proteins. Age-threshold parameters are reestimated in each replicate. The age-aware transformation replaces the fitted adjusted-phenotype variance denominator with p(1-p), preserving the fitted threshold-density and K-versus-sample-prevalence factors. The age-unaware transformation uses the standard cumulative-prevalence density contrast without conditioning the thresholds on age. Both transformations use the same simulated phenotypes and observed-scale REML fit in every replicate. Dashed line: generating PDV. Error bars: 95% Student-t Monte Carlo confidence intervals for the mean, not confidence intervals for individual estimates.",file.path(TABLE_DIR,"Fig2b_legend.txt"))

# Paired bivariate-vs-trivariate diagnostics from exactly the same simulated
# scenario/replicate.  This is not plotted, but is exported with Fig. 2 so the
# difference in bias/variability can be inspected directly.
P <- dcast(
  A0[estimator %in% c("modelD_bivariate","modelD_trivariate")],
  scenario_id + replicate_id + true_value ~ estimator,
  value.var="estimate"
)
P <- P[is.finite(modelD_bivariate) & is.finite(modelD_trivariate)]
P[,difference_bivariate_minus_trivariate:=modelD_bivariate-modelD_trivariate]
Psum <- P[, {
  n <- .N
  md <- mean(difference_bivariate_minus_trivariate)
  sd_d <- if(n>1L) sd(difference_bivariate_minus_trivariate) else NA_real_
  se_d <- if(n>1L) sd_d/sqrt(n) else NA_real_
  tc <- if(n>1L) qt(.975,n-1L) else NA_real_
  list(
    n_pairs=n,
    mean_bivariate=mean(modelD_bivariate),
    mean_trivariate=mean(modelD_trivariate),
    sd_bivariate=if(n>1L) sd(modelD_bivariate) else NA_real_,
    sd_trivariate=if(n>1L) sd(modelD_trivariate) else NA_real_,
    sd_ratio_bivariate_over_trivariate=if(n>1L && sd(modelD_trivariate)>0) sd(modelD_bivariate)/sd(modelD_trivariate) else NA_real_,
    correlation=if(n>1L) cor(modelD_bivariate,modelD_trivariate) else NA_real_,
    mean_paired_difference=md,
    sd_paired_difference=sd_d,
    paired_difference_ci_low=if(n>1L) md-tc*se_d else NA_real_,
    paired_difference_ci_high=if(n>1L) md+tc*se_d else NA_real_
  )
},by=.(true_value)]

# -----------------------------------------------------------------------------
# b | Cross-interval rP recovery.
#
# Bars show 95% Monte Carlo confidence intervals for mean estimates.
# -----------------------------------------------------------------------------
# Frozen original binary-end-to-end simulation summary: panel c is unchanged.
# Source and Monte Carlo uncertainty are retained in the adapter TSV.
original_summary <- file.path(RESULTS_ROOT,"Figures","source_adapter","Fig2_rP_original_binary.tsv")
B <- fread(original_summary)
stopifnot(nrow(B)==6L, all(B$n>=100L))
B[, `:=`(true_value=r_true, mean_estimate=mean,
          mean_ci_low=mean-qt(.975,n-1L)*mcse,
          mean_ci_high=mean+qt(.975,n-1L)*mcse)]
setorder(B,true_value)

# Final fixed-effect-adjusted simulation correction, identical estimator to
# real data: full three-component mapping plus complete-functional one-step.
correction_root <- Sys.getenv("PROTEINDISEASE_RP_CORRECTED_SIM_ROOT",
  unset=cfg$RP_CORRECTED_SIM_ROOT)
correction_files <- file.path(correction_root,paste0(seq_len(600L),".tsv"))
if (!all(file.exists(correction_files))) stop("Final corrected simulations incomplete")
corrected_raw <- rbindlist(lapply(correction_files,fread),fill=TRUE)
D0 <- corrected_raw[method=="three_component" & assumed_residual_rho==0]
stopifnot(nrow(D0)==600L, all(D0$status=="passed"),
          all(is.finite(D0$corrected_one_step)),uniqueN(D0$id)==600L,
          all(D0[, .N, by=true_r]$N==100L))
D0[, `:=`(estimate=corrected_one_step,true_value=true_r,
           scenario_id=paste0("rp_",true_r))]
D <- summarize_sim(D0,"true_value")
setorder(D,true_value)
fwrite(D0,file.path(TABLE_DIR,"Fig2d_rP_corrected_replicates.tsv"),sep="\t")
fwrite(D,file.path(TABLE_DIR,"Fig2d_rP_corrected_recovery.tsv"),sep="\t")

# Visible range includes every Monte Carlo mean-CI endpoint.
ylo_B <- min(c(-.05,B$mean_ci_low),na.rm=TRUE)
yhi_B <- max(c(1.05,B$mean_ci_high),na.rm=TRUE)
y_pad_B <- .025 * (yhi_B-ylo_B)
ylo_B <- ylo_B-y_pad_B
yhi_B <- yhi_B+y_pad_B

pB <- ggplot()+
  geom_abline(slope=1,intercept=0,linetype="dashed",linewidth=.48,color="grey58")+
  geom_errorbar(data=B,aes(x=true_value,ymin=mean_ci_low,ymax=mean_ci_high),
                width=.025,linewidth=.95,color=col_blue,na.rm=TRUE)+
  scale_x_continuous(
    breaks=c(0,.50,.80,1.00),
    labels=c("0","0.50","0.80","1.00"),
    limits=c(-.04,1.04),
    expand=expansion(mult=0)
  )+
  scale_y_continuous(
    breaks=sort(unique(c(0,.50,.80,1.00))),
    labels=function(x) format(x,trim=TRUE,digits=2),
    limits=c(ylo_B,yhi_B),
    expand=expansion(mult=0)
  )+
  labs(x=expression(paste("True ",r[P])),
       y=expression(paste("Estimated ",r[P])))+
  coord_fixed(ratio=1,clip="off")+
  main_figure_theme(base_size=12.0)+
  theme(
    legend.position="none",
    plot.margin=margin(4,5,4,5)
  )
pB <- main_panel_tag(pB,"b")

# FIG2_COMPACT_BARS_V2
# Scenario positions are categorical; bar heights are mean estimates.
# Black dashed ticks/lines mark generating truth; whiskers are mean MC CIs.
bar_theme <- function() {
  main_figure_theme(base_size=14)+
    theme(legend.position="bottom",legend.direction="vertical",
          legend.text=element_text(size=9),
          legend.key.height=grid::unit(.35,"cm"),
          axis.text=element_text(size=12),axis.title=element_text(size=13),
          panel.grid.major.x=element_blank(),panel.grid.minor=element_blank(),
          plot.margin=margin(5,7,3,5),
          strip.background=element_blank(),strip.text=element_text(size=12))
}
A_bar <- copy(A)
A_bar[,scenario:=factor(true_value,levels=sort(unique(true_value)),
  labels=percent(sort(unique(true_value)),accuracy=1))]
truth_A <- unique(A_bar[,.(scenario,true_value)])
short_labels <- c("Trivariate REML"="Trivariate REML",
                  "Bivariate REML"="Bivariate REML",
                  "Univariate REML without prevalent cases"="Univariate REML without prevalent cases")
pA <- ggplot(A_bar,aes(scenario,mean_estimate,fill=estimator,group=estimator))+
  geom_col(position=position_dodge(width=.8),width=.72)+
  geom_errorbar(aes(ymin=mean_ci_low,ymax=mean_ci_high),
                position=position_dodge(width=.8),width=.16,linewidth=.65)+
  geom_segment(data=truth_A,
    aes(x=as.numeric(scenario)-.43,xend=as.numeric(scenario)+.43,
        y=true_value,yend=true_value),inherit.aes=FALSE,
    linetype="dashed",linewidth=.7,color="black")+
  scale_fill_manual(values=sim_cols,labels=short_labels,drop=FALSE)+
  scale_y_continuous(labels=label_percent(accuracy=1),expand=expansion(mult=c(.04,.06)))+
  labs(x="True PDV",y="Mean estimated PDV",fill=NULL)+bar_theme()
pA <- pA + labs(title=NULL,subtitle=NULL)
pA <- main_panel_tag(pA,"a")
AGE_bar <- copy(AGE)
AGE_bar[,age_setting:=factor(age_r2_true,levels=sort(unique(age_r2_true)),
  labels=percent(sort(unique(age_r2_true)),accuracy=1))]
pAge <- ggplot(AGE_bar,aes(age_setting,mean_estimate,
                         fill=transform_label,group=transform_label))+
  geom_col(position=position_dodge(width=.8),width=.72)+
  geom_errorbar(aes(ymin=ci95_mean_lower,ymax=ci95_mean_upper),
                position=position_dodge(width=.8),width=.16,linewidth=.65)+
  geom_hline(data=AGE_TRUTH,aes(yintercept=pdv_true),
             linetype="dashed",linewidth=.7,color="black")+
  scale_fill_manual(values=AGE_COLS)+
  scale_y_continuous(labels=label_percent(accuracy=1),expand=expansion(mult=c(.02,.06)))+

  labs(x="Liability variance explained\nby fixed effects",y="Mean estimated PDV",fill=NULL)+bar_theme()
pAge <- main_panel_tag(pAge,"b")
# Grouped panel c: retain both estimators, replication counts and MC intervals.
RP <- rbindlist(list(
  data.table(true_value=B$true_value,mean_estimate=B$mean_estimate,
    mean_ci_low=B$mean_ci_low,mean_ci_high=B$mean_ci_high,n=B$n,
    estimator="Trivariate REML"),
  data.table(true_value=D$true_value,mean_estimate=D$mean_estimate,
    mean_ci_low=D$mean_ci_low,mean_ci_high=D$mean_ci_high,n=D$n_replicates,
    estimator="Trivariate REML + bias correction")))
RP[,estimator:=factor(estimator,levels=c("Trivariate REML",
                                        "Trivariate REML + bias correction"))]
RP[,scenario:=factor(true_value,levels=c(0,.5,.8,.95,.99,1),
                     labels=c("0.00","0.50","0.80","0.95","0.99","1.00"))]
rp_truth <- unique(RP[,.(scenario,true_value)])
rp_limits <- range(c(-.25,1.08,RP$mean_ci_low,RP$mean_ci_high),finite=TRUE)
pB <- ggplot(RP,aes(scenario,mean_estimate,fill=estimator,group=estimator))+
  geom_col(position=position_dodge(width=.8),width=.72)+
  geom_errorbar(aes(ymin=mean_ci_low,ymax=mean_ci_high),
    position=position_dodge(width=.8),width=.16,linewidth=.65)+
  geom_segment(data=rp_truth,aes(x=as.numeric(scenario)-.43,
    xend=as.numeric(scenario)+.43,y=true_value,yend=true_value),
    inherit.aes=FALSE,linetype="dashed",linewidth=.7,color="black")+
  scale_fill_manual(values=c("Trivariate REML"=col_blue,
    "Trivariate REML + bias correction"=col_green),drop=FALSE)+
  scale_y_continuous(limits=rp_limits,breaks=seq(-.25,1,.25),
    expand=expansion(mult=0))+
  labs(x=expression(paste("True ",r[P])),
       y=expression(paste("Mean estimated ",r[P])),fill=NULL)+bar_theme()
pB <- main_panel_tag(pB,"c")
FIG <- patchwork::wrap_plots(list(pA,pAge,pB),nrow=1,widths=c(1.1,1.1,1.15))
ggsave(file.path(FIGURE_DIR,"Fig2.pdf"),FIG,width=15.5,height=5.2,device=cairo_pdf,bg="white")
ggsave(file.path(FIGURE_DIR,"Fig2.png"),FIG,width=15.5,height=5.2,dpi=400,bg="white")
for (tag in c("a","b","c")) {
  p <- switch(tag,a=pA,b=pAge,c=pB)
  ggsave(file.path(FIGURE_DIR,paste0("Fig2",tag,".pdf")),p,
         width=5.3,height=5.2,device=cairo_pdf,bg="white")
}
fwrite(RP,file.path(TABLE_DIR,"Fig2c_rP_grouped_simulation_recovery.tsv"),sep="\t")

A[,normalization_version:="legacy_adjusted_variance_ratio"]
fwrite(A,file.path(TABLE_DIR,"Fig2a_PDV_simulation_recovery.tsv"),sep="\t")
fwrite(Psum,file.path(TABLE_DIR,"Fig2a_bivariate_vs_trivariate_paired.tsv"),sep="\t")
fwrite(B,file.path(TABLE_DIR,"Fig2c_rP_simulation_recovery.tsv"),sep="\t")
message("Figure 2 simulation validation written to ",file.path(FIGURE_DIR,"Fig2.pdf"))

writeLines(c("a, Original PDV-estimator comparison under the recorded age-aware ratio normalization. These historical replicate summaries do not retain the bivariate/trivariate observed-scale variance components required for exact re-expression under the revised normalization. Panel b directly evaluates the revised age-aware normalization. Panel a has not been relabeled as a revised-normalization result.","The original settings and retained replicate counts are provided in Fig2a_PDV_simulation_recovery.tsv; retained counts can be below the planned 100 per setting because unavailable/nonfinite fits are not imputed."),file.path(TABLE_DIR,"Fig2a_normalization_review_note.txt"))
