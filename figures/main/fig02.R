#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

# Run from the checkout root. Read the outputs of the three simulation
# collectors from one results directory and write only figure artifacts.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript figures/main/fig02.R <run-directory> <output-directory>")
}
results_root <- normalizePath(args[1])
simulation_root <- file.path(results_root, "01_simulations")
FIGURE_DIR <- args[2]
TABLE_DIR <- file.path(FIGURE_DIR, "tables")
source("figures/R/manuscript_helpers.R")
source("figures/R/main_figure_style.R")

dir.create(FIGURE_DIR,recursive=TRUE,showWarnings=FALSE)
dir.create(TABLE_DIR,recursive=TRUE,showWarnings=FALSE)

sim_root <- file.path(simulation_root, "primary", "pdv_rp_validation")
infile <- file.path(sim_root,"full","summary","pdv_estimator_validation_results.tsv")
if (!file.exists(infile)) {
  stop("Missing canonical full PDV-estimator simulation collection: ", infile,
       "\nRun the PDV estimator simulation collector for the full design.")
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

# Panel b uses the one-step unbounded rP estimator used in the real-data
# temporal analysis. These simulations are collected separately by step 71.
rp_infile <- file.path(
  file.path(simulation_root, "primary", "rp_onestep_validation"), "full", "summary", "all_results.tsv"
)
if (!file.exists(rp_infile)) {
  stop(
    "Missing FINAL full one-step rP simulation collection: ", rp_infile,
    "\nRun the full one-step correlation simulation and its collector.",
    ""
  )
}
d_rp <- fread(rp_infile)
need_rp <- c(
  "family","estimator","estimate","fit_ok","true_value",
  "pdv_early","pdv_late","scenario_id","replicate_id"
)
miss_rp <- setdiff(need_rp,names(d_rp))
if (length(miss_rp)) {
  stop("One-step rP table lacks columns: ",paste(miss_rp,collapse=", "))
}
d_rp <- d_rp[as.logical(fit_ok) & is.finite(estimate)]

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
  labs(x="Generating PDV",y="Estimated PDV",color=NULL)+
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
age_infile <- file.path(file.path(simulation_root, "secondary", "age_fixed_effect_robustness"),"full","summary",
                        "age_liability_transform_summary.tsv")
if (!file.exists(age_infile)) stop(
  "Missing full age-strength simulation summary: ",age_infile,
  "\nRun the age-liability simulation collector for the full design.")
AGE <- fread(age_infile)
require_columns(AGE,c("pdv_true","age_r2_true","liability_transform",
                      "mean_estimate","ci95_mean_lower","ci95_mean_upper",
                      "n_valid","n_replicates"),"full age-strength simulation summary")
AGE <- AGE[liability_transform %in% c("age_aware","age_invariant") &
           is.finite(pdv_true) & is.finite(age_r2_true)]
if (!nrow(AGE)) stop("No age-strength scenarios in ",age_infile)
if (anyDuplicated(AGE[,.(pdv_true,age_r2_true,liability_transform)]))
  stop("Multiple scenarios share an age/PDV/transform coordinate; stratify before plotting.")
if (any(AGE$n_valid < AGE$n_replicates,na.rm=TRUE))
  warning("Age-strength simulations include failed fits; inspect the exported n_valid/n_replicates.")
AGE <- AGE[n_valid > 1 & is.finite(mean_estimate) &
           is.finite(ci95_mean_lower) & is.finite(ci95_mean_upper)]
if (!nrow(AGE[abs(pdv_true-.20)<1e-12]))
  stop("No usable true-PDV=20% age-strength simulations in ",age_infile)
coverage <- AGE[,.(n_transforms=uniqueN(liability_transform)),by=.(pdv_true,age_r2_true)]
if (any(coverage$n_transforms != 2L))
  stop("An age/PDV setting is missing one of its two liability transformations.")
AGE[,transform_label:=factor(liability_transform,
  levels=c("age_aware","age_invariant"),
  labels=c("Age-aware transformation","Age-invariant transformation"))]
AGE[,pdv_label:=paste0("Generating PDV = ",scales::percent(pdv_true,accuracy=1))]
setorder(AGE,pdv_true,age_r2_true,liability_transform)
AGE_TRUTH <- unique(AGE[,.(pdv_label,pdv_true)])
AGE_COLS <- c("Age-aware transformation"=col_blue,
              "Age-invariant transformation"="#666666")
pAge <- ggplot(AGE,aes(x=age_r2_true,y=mean_estimate,
                      color=transform_label,group=transform_label))+
  geom_hline(data=AGE_TRUTH,aes(yintercept=pdv_true),
             linetype="dashed",linewidth=.48,color="grey58")+
  geom_errorbar(aes(ymin=ci95_mean_lower,ymax=ci95_mean_upper),
                width=.006,linewidth=.75,position=position_dodge(width=.012))+
  scale_color_manual(values=AGE_COLS)+
  scale_x_continuous(labels=label_percent(accuracy=1),
                     breaks=sort(unique(AGE$age_r2_true)))+
  scale_y_continuous(labels=label_percent(accuracy=1))+
  facet_wrap(~pdv_label,nrow=1)+
  labs(x="Generating liability variance explained by age",y="Estimated PDV",
       color=NULL,
       subtitle="Same bivariate REML fit, two liability transformations")+
  main_figure_theme(base_size=10.5)+
  theme(legend.position="bottom",legend.direction="vertical",
        legend.text=element_text(size=9),legend.key.height=grid::unit(.30,"cm"),
        strip.background=element_blank(),strip.text=element_text(size=10),
        plot.subtitle=element_text(size=9),plot.margin=margin(4,5,4,5))
pA_overview <- pA
pA <- pA_overview / pAge + plot_layout(heights=c(1.15,1))
fwrite(AGE,file.path(TABLE_DIR,"Fig2a_age_strength_sensitivity.tsv"),sep="\t")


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
B0 <- d_rp[
  family=="rp_gaussian_exact" &
  estimator=="one_step_unbounded_r_v9" &
  is.finite(pdv_early) & is.finite(pdv_late) &
  abs(pdv_early-.20)<1e-12 & abs(pdv_late-.20)<1e-12
]
if (!nrow(B0)) {
  stop(
    "No primary one-step exact-Gaussian rP simulation rows found in ",
    rp_infile
  )
}

B <- summarize_sim(B0, "true_value")
setorder(B,true_value)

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
  labs(x=expression(paste("Generating ",r[P])),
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
          legend.text=element_text(size=11),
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
  labs(x="Generating PDV",y="Mean estimated PDV",fill=NULL)+bar_theme()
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
  facet_wrap(~pdv_label,nrow=1)+
  labs(x="Liability variance explained\nby age",y="Mean estimated PDV",fill=NULL)+bar_theme()
pAge <- main_panel_tag(pAge,"b")
B_bar <- copy(B)
B_bar[,scenario:=factor(true_value,levels=sort(unique(true_value)),
  labels=format(sort(unique(true_value)),trim=TRUE,digits=3))]
pB <- ggplot(B_bar,aes(scenario,mean_estimate))+
  geom_col(fill=col_blue,width=.65)+
  geom_errorbar(aes(ymin=mean_ci_low,ymax=mean_ci_high),width=.17,linewidth=.65)+
  geom_segment(aes(x=as.numeric(scenario)-.4,xend=as.numeric(scenario)+.4,
                   y=true_value,yend=true_value),linetype="dashed",linewidth=.7)+
  scale_y_continuous(expand=expansion(mult=c(.04,.06)))+
  labs(x=expression(paste("Generating ",r[P])),
       y=expression(paste("Mean estimated ",r[P])))+bar_theme()+
  theme(legend.position="none")
pB <- main_panel_tag(pB,"c")
FIG <- patchwork::wrap_plots(list(pA,pAge,pB),nrow=1,widths=c(1.15,1.15,1))
ggsave(file.path(FIGURE_DIR,"Fig2.pdf"),FIG,width=13.5,height=4.9,device=grDevices::pdf,bg="white")
ggsave(file.path(FIGURE_DIR,"Fig2.png"),FIG,width=13.5,height=4.9,dpi=400,bg="white")
ggsave(file.path(FIGURE_DIR,"Fig2a.pdf"),pA,width=4.8,height=4.9,device=grDevices::pdf,bg="white")
ggsave(file.path(FIGURE_DIR,"Fig2b.pdf"),pAge,width=4.8,height=4.9,device=grDevices::pdf,bg="white")
ggsave(file.path(FIGURE_DIR,"Fig2c.pdf"),pB,width=4.3,height=4.9,device=grDevices::pdf,bg="white")

fwrite(A,file.path(TABLE_DIR,"Fig2a_PDV_simulation_recovery.tsv"),sep="\t")
fwrite(Psum,file.path(TABLE_DIR,"Fig2a_bivariate_vs_trivariate_paired.tsv"),sep="\t")
fwrite(B,file.path(TABLE_DIR,"Fig2b_rP_simulation_recovery.tsv"),sep="\t")
message("Figure 2 simulation validation written to ",file.path(FIGURE_DIR,"Fig2.pdf"))
