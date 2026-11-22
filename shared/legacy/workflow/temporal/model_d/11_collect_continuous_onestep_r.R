#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=1L) stop('Usage: Rscript temporal/model_d/11_collect_continuous_onestep_r.R config.R')
e <- new.env(parent=baseenv()); sys.source(normalizePath(args[1]),envir=e); cfg <- as.list(e)
root <- file.path(cfg$TEMPORAL_MODEL_D_CONTINUOUS_TIME_ROOT,'protein')
files <- list.files(root,pattern='^continuous_time_r_onestep\\.tsv$',recursive=TRUE,full.names=TRUE)
if(!length(files)) stop('No continuous-time one-step protein files found under ',root)
d <- rbindlist(lapply(files,function(f)tryCatch(fread(f),error=function(e)NULL)),fill=TRUE,use.names=TRUE)
if(!nrow(d)) stop('No readable continuous-time one-step rows')

# Backward-compatible defaults: old/failed sidecars may not yet have v2 fields.
logical_cols <- c('r_point_estimate_ok','r_se_ok','alpha_se_ok','time_score_ok','geometry_ok','exact_updated_global_covariance_valid')
numeric_cols <- c('r_onestep','r_se','p_r_equal_0','p_r_equal_1','r_base_psd','r_correction',
                  'alpha_base_psd','alpha_onestep','alpha_correction','alpha_se','z_alpha_equal_1','p_alpha_attenuation',
                  'time_score_Q','time_score_df','p_time_score',
                  'PDV_early_psd','PDV_late_psd','PDV_cov_early_late_psd','PDV_aligned_late_psd',
                  'PDV_orthogonal_late_psd','PDV_aligned_change_psd','PDV_total_change_psd','geometry_identity_error')
character_cols <- c('time_score_method','time_score_failure_reason','failure_reason')
for(nm in setdiff(logical_cols,names(d))) d[,(nm):=FALSE]
for(nm in setdiff(numeric_cols,names(d))) d[,(nm):=NA_real_]
for(nm in setdiff(character_cols,names(d))) d[,(nm):=NA_character_]

d[,valid:=as.logical(r_point_estimate_ok)&is.finite(r_onestep)]
d[,se_valid:=valid&as.logical(r_se_ok)&is.finite(r_se)&r_se>0]
d[,q_r_equal_0:=NA_real_]; d[se_valid==TRUE,q_r_equal_0:=p.adjust(p_r_equal_0,'BH')]
d[,q_r_equal_1:=NA_real_]; d[se_valid==TRUE,q_r_equal_1:=p.adjust(p_r_equal_1,'BH')]

# Baseline-aligned retention coefficient alpha=C_early,late/V_early.
# One-sided attenuation test: H0 alpha>=1 vs HA alpha<1.
d[,alpha_test_ok:=as.logical(alpha_se_ok)&is.finite(alpha_onestep)&is.finite(alpha_se)&alpha_se>0&is.finite(p_alpha_attenuation)]
d[,q_alpha_attenuation:=NA_real_]
d[alpha_test_ok==TRUE,q_alpha_attenuation:=p.adjust(p_alpha_attenuation,'BH')]
d[,attenuation_FDR:=alpha_test_ok&q_alpha_attenuation<.05]

# Efficient 2-df score test for adding the two temporal component parameters.
d[,time_test_ok:=as.logical(time_score_ok)&is.finite(time_score_Q)&is.finite(p_time_score)]
d[,q_time_score:=NA_real_]
d[time_test_ok==TRUE,q_time_score:=p.adjust(p_time_score,'BH')]
d[,time_FDR:=time_test_ok&q_time_score<.05]

# Geometry is display-only and comes from the stable PSD continuous fit.
d[,geometry_valid:=as.logical(geometry_ok)&is.finite(PDV_early_psd)&PDV_early_psd>0&
   is.finite(PDV_late_psd)&PDV_late_psd>=0&is.finite(PDV_aligned_change_psd)&
   is.finite(PDV_orthogonal_late_psd)&PDV_orthogonal_late_psd>=0]

# Direct comparison with the primary broad-window one-step estimator.
bf <- file.path(cfg$TEMPORAL_MODEL_D_BROAD_WINDOW_ROOT,'one_step_r_all_protein.tsv')
b <- if(file.exists(bf)) fread(bf) else data.table()
if(nrow(b)) {
  b[,broad_point_ok:=as.logical(r_point_estimate_ok)&is.finite(r_onestep)]
  b[,broad_se_ok:=broad_point_ok&as.logical(r_se_ok)&is.finite(r_se)&r_se>0]
  b[,p_broad_equal_0:=NA_real_]; b[broad_se_ok==TRUE,p_broad_equal_0:=2*pnorm(-abs(r_onestep/r_se))]
  b[,q_broad_equal_0:=NA_real_]; b[broad_se_ok==TRUE,q_broad_equal_0:=p.adjust(p_broad_equal_0,'BH')]
  b[,p_broad_equal_1:=NA_real_]; b[broad_se_ok==TRUE,p_broad_equal_1:=2*pnorm(-abs((r_onestep-1)/r_se))]
  b[,q_broad_equal_1:=NA_real_]; b[broad_se_ok==TRUE,q_broad_equal_1:=p.adjust(p_broad_equal_1,'BH')]
  b <- b[,.(code,r_broad=r_onestep,se_broad=r_se,broad_point_ok,broad_se_ok,q_broad_equal_0,q_broad_equal_1)]
  cmp <- merge(d[,.(code,r_continuous=r_onestep,se_continuous=r_se,
                    continuous_point_ok=valid,continuous_se_ok=se_valid,
                    q_continuous_equal_0=q_r_equal_0,q_continuous_equal_1=q_r_equal_1,
                    r_base_continuous=r_base_psd,r_correction_continuous=r_correction,
                    exact_updated_global_covariance_valid)],b,by='code',all=FALSE)
  cmp[,pair_valid:=continuous_point_ok&broad_point_ok&is.finite(r_continuous)&is.finite(r_broad)]
  cmp[,pair_se_valid:=pair_valid&continuous_se_ok&broad_se_ok]
  cmp[,both_nonzero_FDR:=pair_se_valid&q_continuous_equal_0<.05&q_broad_equal_0<.05]
  cmp[,delta_continuous_minus_broad:=r_continuous-r_broad]
} else cmp <- data.table()

ok <- d[valid==TRUE]
sm <- data.table(
  n_total=nrow(d),n_point_ok=sum(d$valid,na.rm=TRUE),n_se_ok=sum(d$se_valid,na.rm=TRUE),
  n_FDR_nonzero=sum(d$q_r_equal_0<.05,na.rm=TRUE),
  n_FDR_diff_from_1=sum(d$q_r_equal_1<.05,na.rm=TRUE),
  median_r=if(nrow(ok))median(ok$r_onestep)else NA_real_,
  median_se=if(any(d$se_valid))median(d[se_valid==TRUE]$r_se)else NA_real_,
  n_above_1=sum(ok$r_onestep>1,na.rm=TRUE),
  n_exact_update_globally_valid=sum(ok$exact_updated_global_covariance_valid%in%TRUE,na.rm=TRUE),
  n_alpha_test=sum(d$alpha_test_ok,na.rm=TRUE),
  n_attenuation_FDR=sum(d$attenuation_FDR,na.rm=TRUE),
  median_alpha=if(any(d$alpha_test_ok))median(d[alpha_test_ok==TRUE]$alpha_onestep)else NA_real_,
  n_time_score_test=sum(d$time_test_ok,na.rm=TRUE),
  n_time_FDR=sum(d$time_FDR,na.rm=TRUE),
  n_geometry_valid=sum(d$geometry_valid,na.rm=TRUE),
  max_geometry_identity_error=if(any(d$geometry_valid))max(abs(d[geometry_valid==TRUE]$geometry_identity_error),na.rm=TRUE)else NA_real_
)
if(nrow(cmp)) {
  cc <- cmp[pair_se_valid==TRUE]
  cc_broad_sig <- cc[q_broad_equal_0<.05]
  cc_both_sig <- cc[both_nonzero_FDR==TRUE]
  sm[,`:=`(
    n_broad_pairs=nrow(cmp[pair_valid==TRUE]),n_broad_pairs_with_SE=nrow(cc),
    n_broad_nonzero_FDR_pairs=nrow(cc_broad_sig),n_both_nonzero_FDR=nrow(cc_both_sig),
    pearson_broad=if(nrow(cc)>2)cor(cc$r_continuous,cc$r_broad)else NA_real_,
    spearman_broad=if(nrow(cc)>2)cor(cc$r_continuous,cc$r_broad,method='spearman')else NA_real_,
    mean_delta_from_broad=if(nrow(cc))mean(cc$delta_continuous_minus_broad)else NA_real_,
    median_delta_from_broad=if(nrow(cc))median(cc$delta_continuous_minus_broad)else NA_real_,
    mean_abs_delta_from_broad=if(nrow(cc))mean(abs(cc$delta_continuous_minus_broad))else NA_real_,
    mean_abs_delta_on_broad_nonzero_FDR=if(nrow(cc_broad_sig))mean(abs(cc_broad_sig$delta_continuous_minus_broad))else NA_real_,
    pearson_on_broad_nonzero_FDR=if(nrow(cc_broad_sig)>2)cor(cc_broad_sig$r_continuous,cc_broad_sig$r_broad)else NA_real_,
    n_abs_delta_gt_0_1=if(nrow(cc))sum(abs(cc$delta_continuous_minus_broad)>.1)else NA_integer_,
    n_abs_delta_gt_0_2=if(nrow(cc))sum(abs(cc$delta_continuous_minus_broad)>.2)else NA_integer_
  )]
}

# Compact table specifically for Fig. 6c and manuscript reporting.
c_summary <- data.table(
  n_time_test=sum(d$time_test_ok,na.rm=TRUE),
  n_time_FDR=sum(d$time_FDR,na.rm=TRUE),
  n_attenuation_test=sum(d$alpha_test_ok,na.rm=TRUE),
  n_attenuation_FDR=sum(d$attenuation_FDR,na.rm=TRUE),
  n_geometry_valid=sum(d$geometry_valid,na.rm=TRUE),
  median_aligned_PDV_change=if(any(d$geometry_valid))median(d[geometry_valid==TRUE]$PDV_aligned_change_psd)else NA_real_,
  median_orthogonal_late_PDV=if(any(d$geometry_valid))median(d[geometry_valid==TRUE]$PDV_orthogonal_late_psd)else NA_real_,
  median_total_PDV_change=if(any(d$geometry_valid))median(d[geometry_valid==TRUE]$PDV_total_change_psd)else NA_real_
)

out <- cfg$TEMPORAL_MODEL_D_CONTINUOUS_TIME_ROOT; dir.create(out,recursive=TRUE,showWarnings=FALSE)
fwrite(d,file.path(out,'continuous_time_r_onestep_all_protein.tsv'),sep='\t')
fwrite(sm,file.path(out,'continuous_time_r_onestep_summary_protein.tsv'),sep='\t')
fwrite(c_summary,file.path(out,'continuous_time_halfwindow_geometry_summary_protein.tsv'),sep='\t')
fwrite(d[!(valid%in%TRUE),.(code,failure_reason)],file.path(out,'continuous_time_r_onestep_failures_protein.tsv'),sep='\t')
if(nrow(cmp)) fwrite(cmp,file.path(out,'continuous_vs_broad_rP_protein.tsv'),sep='\t')
print(sm)
cat('\nFig. 6c continuous temporal inference\n====================================\n')
print(c_summary)
if(nrow(cmp)) {
  cat('\nContinuous vs broad-window one-step rP\n=====================================\n')
  print(cmp[pair_valid==TRUE][order(-abs(delta_continuous_minus_broad))][1:min(.N,20),
    .(code,r_broad,se_broad,r_continuous,se_continuous,delta_continuous_minus_broad)])
}
