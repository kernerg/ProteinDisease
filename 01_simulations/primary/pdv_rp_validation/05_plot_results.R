#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)<1L || length(args)>2L) stop("Usage: Rscript 05_plot_results.R config.R [DESIGN]")
config_file <- normalizePath(args[1]); design <- if(length(args)==2L)tolower(args[2]) else "pilot"
this_file <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1]); here <- dirname(normalizePath(this_file))
source(file.path(here, "..", "..", "shared", "simulation_helpers.R")); cfg <- sim_read_config(config_file)
sdir <- sim_summary_dir(cfg,design); fdir <- sim_figure_dir(cfg,design); dir.create(fdir,recursive=TRUE,showWarnings=FALSE)
f <- file.path(sdir,"all_results.tsv"); if(!file.exists(f))stop("Run collection first: ",f)
d <- fread(f); d <- d[as.logical(fit_ok) & is.finite(estimate)]
out <- file.path(fdir,"PDV_rP_simulation_validation.pdf")

# Color-blind-friendly Okabe-Ito palette. Shapes remain distinct so the figure is
# still interpretable in grayscale.
col_blue   <- "#0072B2"
col_green  <- "#009E73"
col_orange <- "#D55E00"
col_gray   <- "#666666"

pdf(out,width=11,height=9.2,useDingbats=FALSE)
op <- par(no.readonly=TRUE)
par(mfrow=c(2,2), mar=c(4.8,5.0,3.5,1.2), las=1,
    cex.axis=.95, cex.lab=1.08, cex.main=1.12)

# A: PDV recovery by estimator across true PDV values.
a <- d[family=="pdv_age_linear" & estimand=="PDV_0to10" &
       estimator %in% c("bivariate_unbounded_lowrank_REML_C0_C10minusC0","trivariate_unbounded_lowrank_REML_C0_C5minusC0_C10minusC5","univariate_prevalent_excluded")]
if(nrow(a)) {
  sm <- a[,.(mean=mean(estimate),se=sd(estimate)/sqrt(.N)),by=.(true_value,estimator)]
  ests <- c("bivariate_unbounded_lowrank_REML_C0_C10minusC0","trivariate_unbounded_lowrank_REML_C0_C5minusC0_C10minusC5","univariate_prevalent_excluded")
  ests <- ests[ests %in% unique(sm$estimator)]
  offs <- setNames(seq(-.014,.014,length.out=length(ests)),ests)
  xr <- range(sm$true_value)+c(-.04,.04)
  yr <- range(c(sm$mean-2*sm$se,sm$mean+2*sm$se,sm$true_value),finite=TRUE)
  plot(NA,xlim=xr,ylim=yr,xlab="True PDV",ylab="Mean estimated PDV",
       main="a  PDV recovery")
  abline(0,1,lty=2,col=col_gray,lwd=1.3)
  pchs <- c(bivariate_unbounded_lowrank_REML_C0_C10minusC0=16, trivariate_unbounded_lowrank_REML_C0_C5minusC0_C10minusC5=17, univariate_prevalent_excluded=15)
  cols <- c(bivariate_unbounded_lowrank_REML_C0_C10minusC0=col_blue, trivariate_unbounded_lowrank_REML_C0_C5minusC0_C10minusC5=col_green, univariate_prevalent_excluded=col_orange)
  for(est in ests) {
    z <- sm[estimator==est]
    x <- z$true_value + offs[[est]]
    arrows(x,z$mean-1.96*z$se,x,z$mean+1.96*z$se,
           angle=90,code=3,length=.045,col=cols[[est]],lwd=1.6)
    points(x,z$mean,pch=pchs[[est]],col=cols[[est]],cex=1.35)
  }
  pretty_est <- c(
    bivariate_unbounded_lowrank_REML_C0_C10minusC0 = "Unconstrained bivariate REML (0-10 y)",
    trivariate_unbounded_lowrank_REML_C0_C5minusC0_C10minusC5 = "Unconstrained trivariate REML (same 0-10 y target)",
    univariate_prevalent_excluded = "Prevalent-excluded univariate REML (C0=0 risk set)"
  )
  legend("topleft",legend=unname(pretty_est[ests]),pch=unname(pchs[ests]),
         col=unname(cols[ests]),bty="n",cex=.67,pt.cex=1.25,y.intersp=1.05)
  mtext("Known generating PDV; points show mean +/- 95% Monte Carlo CI",
        side=3,line=.25,cex=.67,col=col_gray)
} else plot.new()

# B: selection mechanism: induced protein-residual dependence and selected-sample bias.
b <- d[family=="pdv_age_linear" &
       estimator %in% c("univariate_prevalent_excluded","univariate_prevalent_excluded_latent") &
       is.finite(cor_GE_selected)]
if(nrow(b)) {
  yr <- range(b$bias,finite=TRUE); xr <- range(b$cor_GE_selected,finite=TRUE)
  plot(NA,xlim=xr,ylim=yr,
       xlab=expression(paste("Cor(", G[P], ", ", epsilon, " | ", C[0], "=0)")),
       ylab="Selected-sample estimate - true PDV",
       main="b  Selection-induced dependence")
  abline(h=0,lty=2,col=col_gray,lwd=1.2)
  bb <- b[estimator=="univariate_prevalent_excluded"]
  if(nrow(bb)) points(bb$cor_GE_selected,bb$bias,pch=16,
                      col=adjustcolor(col_orange,alpha.f=.72),cex=.72)
  bl <- b[estimator=="univariate_prevalent_excluded_latent"]
  if(nrow(bl)) points(bl$cor_GE_selected,bl$bias,pch=1,
                      col=adjustcolor(col_blue,alpha.f=.80),cex=.82,lwd=1.2)
  if(nrow(bl)>2 && length(unique(bl$cor_GE_selected))>1)
    abline(lm(bias~cor_GE_selected,data=bl),lwd=2.2,col=col_blue)
  legend("topleft",
         legend=c("Binary incidence + liability transform",
                  "Continuous latent liability (no threshold/transform)"),
         pch=c(16,1),col=c(col_orange,col_blue),bty="n",cex=.68,
         pt.cex=c(1.05,1.15),y.intersp=1.05)
  mtext("Conditioning on baseline disease-free status creates protein-residual dependence",
        side=3,line=.65,cex=.63,col=col_gray)
  mtext(sprintf("Before selection: mean full-cohort Cor(G[P], epsilon) = %.3f",
                mean(b$cor_GE_full,na.rm=TRUE)),
        side=3,line=.05,cex=.63,col=col_gray)
} else plot.new()

# C: bivariate vs trivariate unconstrained REML, paired within replicate.
bv <- d[family=="pdv_age_linear" & estimator=="bivariate_unbounded_lowrank_REML_C0_C10minusC0",
        .(scenario_id,replicate_id,biv=estimate)]
tv <- d[family=="pdv_age_linear" & estimator=="trivariate_unbounded_lowrank_REML_C0_C5minusC0_C10minusC5",
        .(scenario_id,replicate_id,tri=estimate)]
cx <- merge(bv,tv,by=c("scenario_id","replicate_id"))
if(nrow(cx)) {
  lim <- range(c(cx$biv,cx$tri),finite=TRUE)
  plot(cx$biv,cx$tri,pch=16,cex=.78,
       col=adjustcolor(col_blue,alpha.f=.72),
       xlab="Bivariate PDV",ylab="Trivariate PDV",
       main="c  Bivariate vs trivariate unconstrained REML",
       xlim=lim,ylim=lim)
  abline(0,1,lty=2,col=col_gray,lwd=1.3)
  mtext(sprintf("Same replicate and same 0-10 y PDV target; mean(bivariate - trivariate) = %.4f",
                mean(cx$biv-cx$tri)),
        side=3,line=.25,cex=.66,col=col_gray)
} else plot.new()

# D: rP recovery. Exact Gaussian is the estimator-calibration experiment;
# nested binary is a deliberate stress test with thresholding and sequential risk-set selection.
g <- d[estimator=="unbounded_cross_interval_component_correlation_onestep" &
       family %in% c("rp_gaussian_exact","rp_nested_binary_stress")]
if(nrow(g)) {
  sm <- g[,.(mean=mean(estimate),se=sd(estimate)/sqrt(.N)),by=.(family,true_value)]
  plot(NA,xlim=c(-.05,1.05),ylim=c(-.15,1.05),
       xlab=expression(paste("True ", r[P])),
       ylab=expression(paste("Mean estimated ", r[P])),
       main=expression(paste("d  Temporal correlation ", r[P], " recovery")))
  abline(0,1,lty=2,col=col_gray,lwd=1.3)
  gg <- sm[family=="rp_gaussian_exact"]
  if(nrow(gg)) {
    arrows(gg$true_value,gg$mean-1.96*gg$se,gg$true_value,gg$mean+1.96*gg$se,
           angle=90,code=3,length=.045,col=col_blue,lwd=1.6)
    points(gg$true_value,gg$mean,pch=16,col=col_blue,cex=1.35)
  }
  ss <- sm[family=="rp_nested_binary_stress"]
  if(nrow(ss)) {
    arrows(ss$true_value,ss$mean-1.96*ss$se,ss$true_value,ss$mean+1.96*ss$se,
           angle=90,code=3,length=.045,col=col_orange,lwd=1.6)
    points(ss$true_value,ss$mean,pch=24,col=col_orange,bg="white",cex=1.40,lwd=1.7)
  }
  legend("topleft",
         legend=c("Exact Gaussian: generated from the fitted REML covariance model",
                  "Nested binary stress: thresholded disease + sequential risk-set selection"),
         pch=c(16,24),col=c(col_blue,col_orange),pt.bg=c(NA,"white"),
         bty="n",cex=.63,pt.cex=1.20,y.intersp=1.08)
  mtext("Identity line = recovery of the generating correlation; open triangles are a stress test, not an exact-model bias test",
        side=3,line=.25,cex=.61,col=col_gray)
} else plot.new()

par(op)
dev.off(); cat("Wrote ",out,"\n",sep="")
