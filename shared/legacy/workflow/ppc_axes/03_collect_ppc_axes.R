#!/usr/bin/env Rscript
# ============================================================
# Collect current PPC-axis analyses
# ============================================================
# Primary outputs:
#   hybrid_default_model_per_disease.tsv
#   hybrid_default_model_summary.tsv
#   hybrid_default_individual_PPC_per_disease.tsv
#   hybrid_default_individual_PPC_summary.tsv
#   hybrid_default_cumulative_PPC_per_disease.tsv
#   hybrid_default_cumulative_PPC_summary.tsv
#   cumulative_removal_addback_summary.tsv           [k=0..10 convergence]
# Optional sensitivity outputs:
#   individual_PPC_summary_common_diseases.tsv       [two-random]
#   empirical_bayes_spectral_first10_summary.tsv     [exploratory]
#   ppc_axes_disease_status.tsv

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=1L) stop("Usage: Rscript ppc_axes/03_collect_ppc_axes.R config.R")
config_file <- normalizePath(args[1])
e <- new.env(parent=baseenv()); sys.source(config_file,envir=e); cfg <- as.list(e)

root <- cfg$PPC_AXES_OUTROOT
summary_dir <- file.path(root,"summary")
dir.create(summary_dir,recursive=TRUE,showWarnings=FALSE)

this_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])
package_root <- dirname(dirname(dirname(normalizePath(this_file))))
local_disease_list <- file.path(package_root, "workflow", "legacy", "fresh_build", "diseases.txt")
if (!file.exists(local_disease_list)) stop("Missing package disease list: ", local_disease_list)
codes <- trimws(readLines(local_disease_list,warn=FALSE))
codes <- codes[grepl("^[A-Z][0-9][0-9]$",codes)]

weighted_summary <- function(x,w) {
  ok <- is.finite(x) & is.finite(w) & w>0
  if (!any(ok)) return(c(mean=NA_real_,se=NA_real_,n=0,weight=0))
  x <- x[ok]; w <- w[ok]
  mu <- sum(w*x)/sum(w)
  neff <- sum(w)^2/sum(w^2)
  v <- sum(w*(x-mu)^2)/sum(w)
  c(mean=mu,se=if(neff>1)sqrt(v/neff) else NA_real_,n=length(x),weight=sum(w))
}

# ---------------------------------------------------------------------------
# Individual PPC1-PPC10 exact two-random decomposition
# ---------------------------------------------------------------------------
ind_files <- list.files(
  file.path(root,"individual"), pattern="^summary\\.tsv$",
  recursive=TRUE, full.names=TRUE
)
if (length(ind_files)) {
  IND <- rbindlist(lapply(ind_files,fread),fill=TRUE)
  if (anyDuplicated(IND[,.(code,PPC_number)])) stop("Duplicate individual PPC results")
  setorder(IND,PPC_number,code)
  fwrite(IND,file.path(summary_dir,"individual_PPC_per_disease.tsv"),sep="\t")

  valid <- IND[
    fit_ok %in% TRUE & nested_null_ok %in% TRUE &
    full_null_matches_reference %in% TRUE &
    is.finite(H_PPC) & is.finite(H_remainder) & is.finite(H_protein_total) &
    H_protein_total>0 & is.finite(n_incident_0to10) & n_incident_0to10>0
  ]

  common_codes <- Reduce(intersect,lapply(seq_len(cfg$MAX_PPC),function(j)
    unique(valid[PPC_number==j,code])
  ))

  summarize_axes <- function(common_only) {
    rbindlist(lapply(seq_len(cfg$MAX_PPC),function(j) {
      d <- valid[PPC_number==j]
      if (common_only) d <- d[code %in% common_codes]
      w <- d$n_incident_0to10
      den <- sum(w*d$H_protein_total,na.rm=TRUE)
      num <- sum(w*d$H_PPC,na.rm=TRUE)
      frac <- if (nrow(d) && is.finite(den) && den>0) num/den else NA_real_
      pv <- if(nrow(d)) unique(d$proteome_variance_fraction) else NA_real_
      if(length(pv)!=1L) pv <- NA_real_
      data.table(
        PPC_number=j,
        PPC=paste0("PPC",j),
        proteome_variance_fraction=pv,
        disease_component_fraction=frac,
        enrichment_vs_proteomic_variance=frac/pv,
        incident_case_weighted_mean_share=if(nrow(d)) weighted.mean(d$disease_component_fraction,w) else NA_real_,
        n_diseases=nrow(d),
        total_incident_cases=sum(w,na.rm=TRUE),
        disease_set=if(common_only) "common valid disease set across PPC1-PPC10" else "all valid diseases for this PPC",
        n_common_across_10=length(common_codes)
      )
    }))
  }

  fwrite(summarize_axes(FALSE),file.path(summary_dir,"individual_PPC_summary_all_available.tsv"),sep="\t")
  fwrite(summarize_axes(TRUE),file.path(summary_dir,"individual_PPC_summary_common_diseases.tsv"),sep="\t")
} else {
  IND <- data.table()
  warning("No individual PPC-axis summaries found")
}

# ---------------------------------------------------------------------------
# Cumulative removal-only vs matched fixed add-back
# ---------------------------------------------------------------------------
cum_files <- list.files(
  file.path(root,"cumulative"), pattern="^cumulative_removal_addback\\.tsv$",
  recursive=TRUE, full.names=TRUE
)
if (length(cum_files)) {
  CUM <- rbindlist(lapply(cum_files,fread),fill=TRUE)
  if (anyDuplicated(CUM[,.(code,k)])) stop("Duplicate cumulative disease/k results")
  setorder(CUM,code,k)
  fwrite(CUM,file.path(summary_dir,"cumulative_removal_addback_per_disease.tsv"),sep="\t")

  valid_cum <- CUM[
    removed_fit_ok %in% TRUE & fixed_fit_ok %in% TRUE &
    is.finite(n_incident_0to10) & n_incident_0to10>0 &
    is.finite(pi2_removed_only) & is.finite(pi2_reincorporated)
  ]

  # The main k=0..10 trajectory must use one identical disease set at every k;
  # otherwise missing fits at larger k could create an artificial trajectory.
  common_cum_codes <- Reduce(intersect,lapply(0:cfg$MAX_PPC,function(kk)
    unique(valid_cum[k==kk,code])
  ))

  summarize_cumulative <- function(common_only) {
    D <- if (common_only) valid_cum[code %in% common_cum_codes] else valid_cum
    D[, {
      a <- weighted_summary(pi2_removed_only,n_incident_0to10)
      b <- weighted_summary(pi2_remainder_with_fixed,n_incident_0to10)
      c <- weighted_summary(pi2_fixed_PPC,n_incident_0to10)
      d <- weighted_summary(pi2_reincorporated,n_incident_0to10)
      f <- weighted_summary(pi2_full_reference,n_incident_0to10)
      .(
        n_diseases=.N,
        total_incident_cases=sum(n_incident_0to10),
        cumulative_natural_proteome_variance_fraction=unique(cumulative_natural_proteome_variance_fraction)[1],
        mean_pi2_full_reference=f[["mean"]],
        mean_pi2_removed_only=a[["mean"]],
        se_pi2_removed_only=a[["se"]],
        mean_pi2_remainder_with_fixed=b[["mean"]],
        mean_pi2_fixed_PPC=c[["mean"]],
        mean_pi2_reincorporated=d[["mean"]],
        se_pi2_reincorporated=d[["se"]],
        gain_from_fixed_addback=d[["mean"]]-a[["mean"]],
        removed_only_vs_full=a[["mean"]]/f[["mean"]],
        reincorporated_vs_full=d[["mean"]]/f[["mean"]],
        disease_set=if(common_only) "common valid disease set across k=0..10" else "all valid diseases for this k",
        n_common_across_k=length(common_cum_codes)
      )
    },by=k]
  }

  CS_all <- summarize_cumulative(FALSE)
  CS <- summarize_cumulative(TRUE)
  setorder(CS_all,k); setorder(CS,k)
  fwrite(CS_all,file.path(summary_dir,"cumulative_removal_addback_summary_all_available.tsv"),sep="\t")
  fwrite(CS,file.path(summary_dir,"cumulative_removal_addback_summary.tsv"),sep="\t")
  HYCONV <- CS[,.(
    k,
    cumulative_natural_proteome_variance_fraction,
    n_diseases,
    total_incident_cases,
    mean_hybrid_PDV_liability=mean_pi2_reincorporated,
    se_hybrid_PDV_liability=se_pi2_reincorporated,
    mean_fullK_reference_PDV_liability=mean_pi2_full_reference,
    hybrid_vs_fullK=reincorporated_vs_full,
    disease_set,
    n_common_across_k
  )]
  fwrite(HYCONV,file.path(summary_dir,"hybrid_k_convergence_summary.tsv"),sep="\t")
} else {
  CUM <- data.table()
  warning("No cumulative PPC removal/add-back summaries found")
}

# ---------------------------------------------------------------------------
# DEFAULT HYBRID MODEL: PPC1-MAX_PPC fixed + PPC>(MAX_PPC) random remainder
# ---------------------------------------------------------------------------
hybrid_summary_files <- list.files(
  file.path(root,"hybrid_default"), pattern="^summary\\.tsv$",
  recursive=TRUE, full.names=TRUE
)
if (length(hybrid_summary_files)) {
  HY <- rbindlist(lapply(hybrid_summary_files,fread),fill=TRUE)
  if (anyDuplicated(HY$code)) stop("Duplicate default-hybrid disease summaries")
  setorder(HY,code)
  fwrite(HY,file.path(summary_dir,"hybrid_default_model_per_disease.tsv"),sep="\t")

  valid_hy <- HY[
    fit_ok %in% TRUE & is.finite(n_incident_0to10) & n_incident_0to10>0 &
    is.finite(hybrid_total_PDV_liability) & hybrid_total_PDV_liability>0 &
    is.finite(classic_full_PDV_liability)
  ]
  if (nrow(valid_hy)) {
    a <- weighted_summary(valid_hy$classic_full_PDV_liability,valid_hy$n_incident_0to10)
    b <- weighted_summary(valid_hy$hybrid_total_PDV_liability,valid_hy$n_incident_0to10)
    c <- weighted_summary(valid_hy$hybrid_random_remainder_PDV_liability,valid_hy$n_incident_0to10)
    d <- weighted_summary(valid_hy$hybrid_fixed_PPC1_J_PDV_liability,valid_hy$n_incident_0to10)
    HYS <- data.table(
      n_diseases=nrow(valid_hy),
      total_incident_cases=sum(valid_hy$n_incident_0to10),
      J_fixed=unique(valid_hy$J_fixed)[1],
      mean_classic_full_PDV_liability=a[["mean"]],
      se_classic_full_PDV_liability=a[["se"]],
      mean_hybrid_total_PDV_liability=b[["mean"]],
      se_hybrid_total_PDV_liability=b[["se"]],
      mean_hybrid_random_remainder_PDV_liability=c[["mean"]],
      mean_hybrid_fixed_PPC1_J_PDV_liability=d[["mean"]],
      hybrid_total_vs_classic_full=b[["mean"]]/a[["mean"]]
    )
    fwrite(HYS,file.path(summary_dir,"hybrid_default_model_summary.tsv"),sep="\t")
  }

  hybrid_axis_files <- list.files(
    file.path(root,"hybrid_default"), pattern="^individual_PPC_contributions\\.tsv$",
    recursive=TRUE, full.names=TRUE
  )
  hybrid_cum_files <- list.files(
    file.path(root,"hybrid_default"), pattern="^cumulative_PPC_contributions\\.tsv$",
    recursive=TRUE, full.names=TRUE
  )

  if (length(hybrid_axis_files)) {
    HYAX <- rbindlist(lapply(hybrid_axis_files,fread),fill=TRUE)
    if (anyDuplicated(HYAX[,.(code,PPC_number)])) stop("Duplicate hybrid individual-PPC rows")
    HYAX <- merge(
      HYAX,
      HY[,.(code,n_incident_0to10,hybrid_total_PDV_liability)],
      by="code",all.x=TRUE,sort=FALSE
    )
    setorder(HYAX,PPC_number,code)
    fwrite(HYAX,file.path(summary_dir,"hybrid_default_individual_PPC_per_disease.tsv"),sep="\t")

    valid_hyax <- HYAX[
      is.finite(PPC_number) & PPC_number>=1 & PPC_number<=cfg$MAX_PPC &
      is.finite(PDV_liability_contribution) &
      is.finite(hybrid_total_PDV_liability) & hybrid_total_PDV_liability>0 &
      is.finite(n_incident_0to10) & n_incident_0to10>0
    ]
    common_hy_codes <- Reduce(intersect,lapply(seq_len(cfg$MAX_PPC),function(j)
      unique(valid_hyax[PPC_number==j,code])
    ))
    HYAXS <- rbindlist(lapply(seq_len(cfg$MAX_PPC),function(j) {
      z <- valid_hyax[PPC_number==j & code %in% common_hy_codes]
      w <- z$n_incident_0to10
      num <- sum(w*z$PDV_liability_contribution,na.rm=TRUE)
      den <- sum(w*z$hybrid_total_PDV_liability,na.rm=TRUE)
      frac <- if(nrow(z) && is.finite(den) && den>0) num/den else NA_real_
      pv <- if(nrow(z)) unique(z$natural_proteome_variance_fraction) else NA_real_
      if(length(pv)!=1L) pv <- NA_real_
      tr <- if(nrow(z)) unique(z$projected_trace_fraction) else NA_real_
      if(length(tr)!=1L) tr <- NA_real_
      data.table(
        PPC_number=j,
        PPC=paste0("PPC",j),
        natural_proteome_variance_fraction=pv,
        projected_trace_fraction=tr,
        hybrid_disease_component_fraction=frac,
        enrichment_vs_natural_proteome_variance=frac/pv,
        enrichment_vs_projected_trace=frac/tr,
        incident_case_weighted_mean_disease_fraction=if(nrow(z))
          weighted.mean(z$fraction_of_hybrid_protein_component,w) else NA_real_,
        n_diseases=nrow(z),
        total_incident_cases=sum(w,na.rm=TRUE),
        n_common_across_10=length(common_hy_codes),
        disease_set="common valid default-hybrid disease set across PPC1-PPC10"
      )
    }))
    fwrite(HYAXS,file.path(summary_dir,"hybrid_default_individual_PPC_summary.tsv"),sep="\t")
  } else {
    HYAX <- data.table()
    warning("No default-hybrid individual PPC contribution files found")
  }

  if (length(hybrid_cum_files)) {
    HYC <- rbindlist(lapply(hybrid_cum_files,fread),fill=TRUE)
    if (anyDuplicated(HYC[,.(code,k)])) stop("Duplicate hybrid cumulative-PPC rows")
    HYC <- merge(
      HYC,
      HY[,.(code,n_incident_0to10,hybrid_total_PDV_liability)],
      by="code",all.x=TRUE,sort=FALSE
    )
    setorder(HYC,k,code)
    fwrite(HYC,file.path(summary_dir,"hybrid_default_cumulative_PPC_per_disease.tsv"),sep="\t")

    valid_hyc <- HYC[
      is.finite(k) & k>=1 & k<=cfg$MAX_PPC &
      is.finite(cumulative_additive_PDV_liability_contribution) &
      is.finite(hybrid_total_PDV_liability) & hybrid_total_PDV_liability>0 &
      is.finite(n_incident_0to10) & n_incident_0to10>0
    ]
    common_hyc_codes <- Reduce(intersect,lapply(seq_len(cfg$MAX_PPC),function(kk)
      unique(valid_hyc[k==kk,code])
    ))
    HYCS <- rbindlist(lapply(seq_len(cfg$MAX_PPC),function(kk) {
      z <- valid_hyc[k==kk & code %in% common_hyc_codes]
      w <- z$n_incident_0to10
      num <- sum(w*z$cumulative_additive_PDV_liability_contribution,na.rm=TRUE)
      den <- sum(w*z$hybrid_total_PDV_liability,na.rm=TRUE)
      frac <- if(nrow(z) && is.finite(den) && den>0) num/den else NA_real_
      pv <- if(nrow(z)) unique(z$cumulative_natural_proteome_variance_fraction) else NA_real_
      if(length(pv)!=1L) pv <- NA_real_
      data.table(
        k=kk,
        cumulative_natural_proteome_variance_fraction=pv,
        cumulative_hybrid_disease_component_fraction=frac,
        cumulative_enrichment_vs_natural_proteome_variance=frac/pv,
        incident_case_weighted_mean_cumulative_fraction=if(nrow(z))
          weighted.mean(z$cumulative_additive_fraction_of_hybrid_protein_component,w) else NA_real_,
        n_diseases=nrow(z),
        total_incident_cases=sum(w,na.rm=TRUE),
        n_common_across_k=length(common_hyc_codes),
        disease_set="common valid default-hybrid disease set across k=1..MAX_PPC"
      )
    }))
    fwrite(HYCS,file.path(summary_dir,"hybrid_default_cumulative_PPC_summary.tsv"),sep="\t")
  } else {
    HYC <- data.table()
    warning("No default-hybrid cumulative PPC contribution files found")
  }
} else {
  HY <- data.table(); HYAX <- data.table(); HYC <- data.table()
  warning("No default-hybrid PPC summaries found")
}

# ---------------------------------------------------------------------------
# Full-K empirical-Bayes posterior spectral diagnostic
# ---------------------------------------------------------------------------
eb_summary_files <- list.files(
  file.path(root,"empirical_bayes"), pattern="^summary\\.tsv$",
  recursive=TRUE, full.names=TRUE
)
if (length(eb_summary_files)) {
  EB <- rbindlist(lapply(eb_summary_files,fread),fill=TRUE)
  if (anyDuplicated(EB$code)) stop("Duplicate empirical-Bayes spectral summaries")
  setorder(EB,code)
  fwrite(EB,file.path(summary_dir,"empirical_bayes_spectral_per_disease.tsv"),sep="\t")

  eb_axis_files <- list.files(
    file.path(root,"empirical_bayes"), pattern="^first10_comparison_to_two_random\\.tsv$",
    recursive=TRUE, full.names=TRUE
  )
  if (length(eb_axis_files)) {
    EBAX <- rbindlist(lapply(eb_axis_files,fread),fill=TRUE)
    if (anyDuplicated(EBAX[,.(code,PPC_number)])) stop("Duplicate empirical-Bayes PPC rows")
    # Attach disease weights from the one-row EB summary rather than relying on
    # path parsing or repeated metadata.
    EBAX <- merge(
      EBAX,
      EB[,.(code,n_incident_0to10)],
      by="code", all.x=TRUE, sort=FALSE
    )
    setorder(EBAX,PPC_number,code)
    fwrite(EBAX,file.path(summary_dir,"empirical_bayes_spectral_first10_per_disease.tsv"),sep="\t")

    valid_eb <- EBAX[
      is.finite(PPC_number) & PPC_number>=1 & PPC_number<=cfg$MAX_PPC &
      is.finite(posterior_EB_contribution_observed) &
      is.finite(posterior_EB_fraction) &
      is.finite(n_incident_0to10) & n_incident_0to10>0
    ]
    common_eb_codes <- Reduce(intersect,lapply(seq_len(cfg$MAX_PPC),function(j)
      unique(valid_eb[PPC_number==j,code])
    ))

    EBS <- rbindlist(lapply(seq_len(cfg$MAX_PPC),function(j) {
      d <- valid_eb[PPC_number==j & code %in% common_eb_codes]
      w <- d$n_incident_0to10
      # Main across-disease fraction is a ratio of weighted contribution sums,
      # parallel to the exact two-random collector.
      num <- sum(w*d$posterior_EB_contribution_observed,na.rm=TRUE)
      total_map <- EB[code %in% d$code,.(code,EB_posterior_second_moment_variance_observed)]
      dd <- merge(d[,.(code,n_incident_0to10)],total_map,by="code",all.x=TRUE,sort=FALSE)
      den <- sum(dd$n_incident_0to10*dd$EB_posterior_second_moment_variance_observed,na.rm=TRUE)
      frac <- if(nrow(d) && is.finite(den) && den>0) num/den else NA_real_
      pv <- if(nrow(d)) unique(d$natural_proteome_variance_fraction) else NA_real_
      if(length(pv)!=1L) pv <- NA_real_
      tr <- if(nrow(d)) unique(d$projected_feature_trace_fraction) else NA_real_
      if(length(tr)!=1L) tr <- NA_real_
      data.table(
        PPC_number=j,
        PPC=paste0("PPC",j),
        natural_proteome_variance_fraction=pv,
        projected_feature_trace_fraction=tr,
        posterior_EB_disease_fraction=frac,
        enrichment_vs_natural_proteome_variance=frac/pv,
        enrichment_vs_projected_trace=frac/tr,
        incident_case_weighted_mean_EB_fraction=if(nrow(d)) weighted.mean(d$posterior_EB_fraction,w) else NA_real_,
        incident_case_weighted_mean_two_random_fraction=if(nrow(d) && any(is.finite(d$two_random_disease_fraction)))
          weighted.mean(d$two_random_disease_fraction,w,na.rm=TRUE) else NA_real_,
        n_diseases=nrow(d),
        total_incident_cases=sum(w,na.rm=TRUE),
        n_common_across_10=length(common_eb_codes),
        disease_set="common valid EB disease set across PPC1-PPC10"
      )
    }))
    fwrite(EBS,file.path(summary_dir,"empirical_bayes_spectral_first10_summary.tsv"),sep="\t")
  } else {
    EBAX <- data.table()
    warning("No empirical-Bayes first10 comparison files found")
  }
} else {
  EB <- data.table()
  EBAX <- data.table()
  warning("No empirical-Bayes spectral summaries found")
}

# ---------------------------------------------------------------------------
# Disease-level completion status
# ---------------------------------------------------------------------------
status <- data.table(code=codes)
status[, hybrid_series_complete := vapply(code,function(cc) {
  if(!nrow(CUM)) return(FALSE)
  x <- CUM[code==cc & fixed_fit_ok %in% TRUE]
  setequal(x$k,0:cfg$MAX_PPC)
},logical(1))]
status[, hybrid_default_complete := vapply(code,function(cc) {
  if(!nrow(HY) || !nrow(HYAX) || !nrow(HYC)) return(FALSE)
  ss <- HY[code==cc & fit_ok %in% TRUE & is.finite(hybrid_total_PDV_liability)]
  aa <- HYAX[code==cc]
  zz <- HYC[code==cc]
  nrow(ss)==1L && setequal(aa$PPC_number,seq_len(cfg$MAX_PPC)) && setequal(zz$k,seq_len(cfg$MAX_PPC))
},logical(1))]
status[, individual_two_random_sensitivity_complete := vapply(code,function(cc) {
  if(!nrow(IND)) return(FALSE)
  x <- IND[code==cc & fit_ok %in% TRUE & nested_null_ok %in% TRUE & full_null_matches_reference %in% TRUE]
  setequal(x$PPC_number,seq_len(cfg$MAX_PPC))
},logical(1))]
status[, empirical_bayes_diagnostic_complete := vapply(code,function(cc) {
  if(!nrow(EB)) return(FALSE)
  nrow(EB[code==cc & is.finite(EB_fraction_sum) & abs(EB_fraction_sum-1)<1e-6])==1L
},logical(1))]
status[, ppc_axes_complete := hybrid_series_complete & hybrid_default_complete]
fwrite(status,file.path(summary_dir,"ppc_axes_disease_status.tsv"),sep="\t")

message("PPC-axis collection complete")
message("  diseases complete for PRIMARY hybrid analysis: ",sum(status$ppc_axes_complete)," / ",nrow(status))
message("  PPC fixed-addback model summary: ",file.path(summary_dir,"hybrid_default_model_summary.tsv"))
message("  PPC fixed-addback individual PPCs: ",file.path(summary_dir,"hybrid_default_individual_PPC_summary.tsv"))
message("  PPC fixed-addback cumulative PPCs: ",file.path(summary_dir,"hybrid_default_cumulative_PPC_summary.tsv"))
message("  k=0..10 convergence: ",file.path(summary_dir,"cumulative_removal_addback_summary.tsv"))
message("  Optional two-random sensitivity: ",file.path(summary_dir,"individual_PPC_summary_common_diseases.tsv"))
message("  Optional EB diagnostic: ",file.path(summary_dir,"empirical_bayes_spectral_first10_summary.tsv"))
