#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
args<-commandArgs(trailingOnly=TRUE);if(length(args)!=1L)stop("Usage: Rscript temporal/model_d/05_collect_continuous_time_model_d.R config.R")
e<-new.env(parent=baseenv());sys.source(normalizePath(args[1]),envir=e);cfg<-as.list(e)
codes<-unique(as.character(fread(cfg$DISEASE_LIST,header=FALSE,fill=TRUE)[[1]]));codes<-codes[grepl("^[A-Z][0-9][0-9]$",codes)]
wm<-function(x,w){o<-is.finite(x)&is.finite(w)&w>0;if(!any(o))return(NA_real_);sum(x[o]*w[o])/sum(w[o])}
val<-function(z,nm,default=NA_real_){if(nrow(z)&&nm%in%names(z))z[[nm]][1] else default}

# Pull 0-10 incident counts from broad-window Model-D results when available.
bw_file<-file.path(cfg$TEMPORAL_MODEL_D_BROAD_WINDOW_ROOT,"temporal_modelD_results.tsv")
bw<-if(file.exists(bw_file))fread(bw_file)else data.table()

one<-function(code,modality){
  d<-file.path(cfg$TEMPORAL_MODEL_D_CONTINUOUS_TIME_ROOT,modality,code)
  f<-file.path(d,"continuous_time_modelD_interaction_test.tsv")
  if(!file.exists(f))return(data.table(code=code,modality=modality,status="missing",component_inference_status="not_applicable"))
  z<-fread(f);if(nrow(z)!=1L)return(data.table(code=code,modality=modality,status="invalid",component_inference_status="not_applicable"))

  # New Fig. 5 component-specific tests live in a sidecar and are deliberately
  # NOT obtained by rerunning or overwriting the unrestricted continuous fit.
  cf<-file.path(d,"continuous_time_modelD_component_inference.tsv")
  ci<-if(file.exists(cf))tryCatch(fread(cf),error=function(e)data.table())else data.table()
  ci_ok<-nrow(ci)==1L

  n10<-NA_integer_
  if(nrow(bw)){
    target_code<-code;target_modality<-modality
    h<-bw[as.character(code)==target_code&as.character(modality)==target_modality]
    if(nrow(h))n10<-as.integer(h$n_incident_0to10[1])
  }

  old_r<-old_p<-NA_real_
  if(modality=="protein"){
    of<-file.path(cfg$TEMPORAL_CONTINUOUS_TIME_ROOT,code,"continuous_time_protein_interaction_test.tsv")
    if(file.exists(of)){
      oz<-fread(of)
      if(nrow(oz)){
        if("rP_implied_0to5_5to10"%in%names(oz))old_r<-as.numeric(oz$rP_implied_0to5_5to10[1])
        if("p_protein_x_time_chisq2"%in%names(oz))old_p<-as.numeric(oz$p_protein_x_time_chisq2[1])
      }
    }
  }

  # The original unrestricted Omega supplies the temporal geometry (rP and
  # panel-c decomposition).  Proper PDV magnitudes are read from the post-hoc
  # sidecar, where they are reconstructed from Omega + Sigma_E + the same
  # age-linear liability conversion used by the broad-window pipeline.
  s0<-as.numeric(val(z,"sigma0_sq_liability"))
  s0T<-as.numeric(val(z,"sigma0T_liability"))
  sT<-as.numeric(val(z,"sigmaT_sq_liability"))
  have_Omega<-all(is.finite(c(s0,s0T,sT)))
  Veff_e<-Veff_l<-Cov_el<-Vavg_component_e<-Vavg_component_l<-dV_component<-rimp<-NA_real_
  if(have_Omega){
    Veff_e<-s0-s0T+0.25*sT
    Veff_l<-s0+s0T+0.25*sT
    Cov_el<-s0-0.25*sT
    if(Veff_e>0&&Veff_l>0)rimp<-Cov_el/sqrt(Veff_e*Veff_l)
    Vavg_component_e<-s0-s0T+sT/3
    Vavg_component_l<-s0+s0T+sT/3
    dV_component<-2*s0T
  }else{
    Veff_e<-as.numeric(val(z,"V_effect_early_0to5_liability",val(z,"V_early_0to5_liability")))
    Veff_l<-as.numeric(val(z,"V_effect_late_5to10_liability",val(z,"V_late_5to10_liability")))
    Cov_el<-as.numeric(val(z,"Cov_early_late_liability"))
    rimp<-as.numeric(val(z,"r_implied_0to5_5to10"))
  }

  # Proper continuous-model PDV estimands and primary panel-a test.
  PDV_e<-if(ci_ok)as.numeric(val(ci,"PDVavg_0to5_liability"))else NA_real_
  PDV_l<-if(ci_ok)as.numeric(val(ci,"PDVavg_5to10_liability"))else NA_real_
  dPDV<-if(ci_ok)as.numeric(val(ci,"delta_PDVavg_5to10_minus_0to5"))else NA_real_
  se_dPDV<-if(ci_ok)as.numeric(val(ci,"SE_delta_PDVavg_wald"))else NA_real_
  p_pdv<-if(ci_ok)as.numeric(val(ci,"p_interval_pdv_change_wald"))else NA_real_
  ok_pdv<-ci_ok&&isTRUE(as.logical(val(ci,"pdv_wald_ok",FALSE)))&&
    all(is.finite(c(PDV_e,PDV_l,dPDV,se_dPDV,p_pdv)))

  # The older sigma0T=0 LRT is retained only as a component-magnitude
  # diagnostic; it is not the PDV-change test used by Fig. 5a.
  p_component_mag<-if(ci_ok)as.numeric(val(ci,"p_interval_component_magnitude_change_chisq1",
                                             val(ci,"p_interval_pdv_change_chisq1_legacy")))else NA_real_
  LRT_component_mag<-if(ci_ok)as.numeric(val(ci,"LRT_interval_component_magnitude_change",
                                               val(ci,"LRT_interval_pdv_change_legacy")))else NA_real_

  p_rem<-if(ci_ok)as.numeric(val(ci,"p_directional_remodeling_chisq1"))else NA_real_
  ok_rem<-ci_ok&&isTRUE(as.logical(val(ci,"fit_ok_rank1",FALSE)))&&
    !isTRUE(as.logical(val(ci,"rank1_degenerate",FALSE)))&&is.finite(p_rem)

  data.table(
    code=code,modality=modality,
    status=if(isTRUE(as.logical(val(z,"fit_ok",FALSE))))"ok"else"fit_failed",
    component_inference_status=if(!ci_ok)"missing"else if(ok_pdv||ok_rem)"available"else"failed",
    n_incident_0to10=n10,
    LRT_component_x_time=as.numeric(val(z,"LRT_component_x_time")),
    p_component_x_time=as.numeric(val(z,"p_component_x_time_chisq2")),
    # Primary panel-a PDV-change inference from the post-hoc sidecar.
    SE_delta_PDVavg=se_dPDV,
    p_interval_pdv_change=p_pdv,
    # Coefficient/component-magnitude sensitivity test (NOT PDV).
    LRT_interval_component_magnitude_change=LRT_component_mag,
    p_interval_component_magnitude_change=p_component_mag,
    LRT_directional_remodeling=if(ci_ok)as.numeric(val(ci,"LRT_directional_remodeling"))else NA_real_,
    p_directional_remodeling=p_rem,
    fit_ok_equal_interval_pdv=ok_pdv,
    fit_ok_rank1=ok_rem,
    rank1_degenerate=if(ci_ok)as.logical(val(ci,"rank1_degenerate",FALSE))else NA,
    sigma0_sq=s0,sigma0T=s0T,sigmaT_sq=sT,
    min_eig_Omega=as.numeric(val(z,"min_eig_Omega")),
    V_early=Veff_e,V_late=Veff_l,Cov_early_late=Cov_el,
    Vavg_component_0to5=Vavg_component_e,Vavg_component_5to10=Vavg_component_l,
    delta_Vavg_component_5to10_minus_0to5=dV_component,
    PDVavg_0to5=PDV_e,PDVavg_5to10=PDV_l,delta_PDVavg_5to10_minus_0to5=dPDV,
    r_continuous=rimp,r_valid=is.finite(rimp),
    old_PSD_r_continuous=old_r,D_minus_old_PSD_r=rimp-old_r,
    old_PSD_p_component_x_time=old_p,
    fit_dir=d,component_inference_file=if(ci_ok)cf else NA_character_
  )
}

R<-rbindlist(lapply(c("protein","snp"),function(m)rbindlist(lapply(codes,one,modality=m),fill=TRUE)),fill=TRUE)
for(nm in c("q_component_x_time","q_interval_pdv_change","q_directional_remodeling"))R[,(nm):=NA_real_]
for(m in c("protein","snp")){
  ii<-which(R$modality==m&R$status=="ok"&is.finite(R$p_component_x_time));if(length(ii))R$q_component_x_time[ii]<-p.adjust(R$p_component_x_time[ii],"BH")
  ii<-which(R$modality==m&R$status=="ok"&R$fit_ok_equal_interval_pdv%in%TRUE&is.finite(R$p_interval_pdv_change));if(length(ii))R$q_interval_pdv_change[ii]<-p.adjust(R$p_interval_pdv_change[ii],"BH")
  ii<-which(R$modality==m&R$status=="ok"&R$fit_ok_rank1%in%TRUE&is.finite(R$p_directional_remodeling));if(length(ii))R$q_directional_remodeling[ii]<-p.adjust(R$p_directional_remodeling[ii],"BH")
}

O<-R[status=="ok"]
S<-O[,{
  n_pdv_test<-sum(fit_ok_equal_interval_pdv%in%TRUE&is.finite(p_interval_pdv_change))
  n_rem_test<-sum(fit_ok_rank1%in%TRUE&is.finite(p_directional_remodeling))
  .(
    n_success=.N,
    n_component_inference=sum(component_inference_status%in%c("available","failed"),na.rm=TRUE),
    n_interval_pdv_change_tested=n_pdv_test,
    n_directional_remodeling_tested=n_rem_test,
    n_nominal_time_interaction=sum(p_component_x_time<.05,na.rm=TRUE),
    n_FDR_time_interaction=sum(q_component_x_time<.05,na.rm=TRUE),
    n_FDR_interval_pdv_change=if(n_pdv_test)sum(q_interval_pdv_change<.05,na.rm=TRUE)else NA_integer_,
    n_FDR_directional_remodeling=if(n_rem_test)sum(q_directional_remodeling<.05,na.rm=TRUE)else NA_integer_,
    caseweighted_r_continuous=wm(r_continuous,n_incident_0to10),
    median_r_continuous=median(r_continuous[is.finite(r_continuous)],na.rm=TRUE),
    n_r_valid=sum(r_valid,na.rm=TRUE),
    fraction_Omega_indefinite=mean(min_eig_Omega<0,na.rm=TRUE),
    caseweighted_PDVavg_0to5=wm(PDVavg_0to5,n_incident_0to10),
    caseweighted_PDVavg_5to10=wm(PDVavg_5to10,n_incident_0to10),
    caseweighted_delta_PDVavg=wm(delta_PDVavg_5to10_minus_0to5,n_incident_0to10)
  )
},by=modality]

P<-R[modality=="protein"&status=="ok",.(code,n_incident_0to10,rP_continuous=r_continuous,p_protein_x_time=p_component_x_time,q_protein_x_time=q_component_x_time,
  p_interval_pdv_change,q_interval_pdv_change,p_directional_remodeling,q_directional_remodeling,V_P_early=PDVavg_0to5,V_P_late=PDVavg_5to10)]
G<-R[modality=="snp"&status=="ok",.(code,rG_continuous=r_continuous,p_snp_x_time=p_component_x_time,q_snp_x_time=q_component_x_time,V_G_early=PDVavg_0to5,V_G_late=PDVavg_5to10)]
PG<-merge(P,G,by="code",all=FALSE)
if(nrow(PG))PG[,`:=`(rG_minus_rP=rG_continuous-rP_continuous,V_G_minus_P_early=V_G_early-V_P_early,V_G_minus_P_late=V_G_late-V_P_late)]
PGS<-if(nrow(PG))PG[,.(n_diseases=.N,caseweighted_rG_minus_rP=wm(rG_minus_rP,n_incident_0to10),
  caseweighted_V_G_minus_P_early=wm(V_G_minus_P_early,n_incident_0to10),caseweighted_V_G_minus_P_late=wm(V_G_minus_P_late,n_incident_0to10),
  pearson_r=if(sum(is.finite(rP_continuous)&is.finite(rG_continuous))>2)cor(rP_continuous,rG_continuous,use="complete.obs")else NA_real_)] else data.table()

out<-cfg$TEMPORAL_MODEL_D_CONTINUOUS_TIME_ROOT;dir.create(out,recursive=TRUE,showWarnings=FALSE)
fwrite(R,file.path(out,"continuous_time_modelD_results.tsv"),sep="\t")
fwrite(S,file.path(out,"continuous_time_modelD_summary.tsv"),sep="\t")
fwrite(R[status!="ok"],file.path(out,"continuous_time_modelD_failures.tsv"),sep="\t")
fwrite(R[status=="ok"&component_inference_status!="available"],file.path(out,"continuous_time_modelD_component_inference_missing_or_failed.tsv"),sep="\t")
fwrite(PG,file.path(out,"continuous_time_modelD_protein_snp_comparison.tsv"),sep="\t")
fwrite(PGS,file.path(out,"continuous_time_modelD_protein_snp_comparison_summary.tsv"),sep="\t")
cat("\nModel D continuous-time temporal analysis\n========================================\n")
print(R[,.N,by=.(modality,status)]);print(S)
cat("\nPost-hoc component inference status\n====================================\n")
print(R[status=="ok",.N,by=.(modality,component_inference_status)])
if(nrow(PGS)){cat("\nProtein-vs-SNP descriptive comparison:\n");print(PGS)}
