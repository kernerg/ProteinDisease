suppressPackageStartupMessages(library(data.table));stopifnot(nzchar(Sys.getenv('SLURM_JOB_ID')))
out<-commandArgs(TRUE)[1];here<-dirname(normalizePath(sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])));source(file.path(here,'transport_helpers.R'))
P<-Sys.getenv("CANONICAL_PAPER_ROOT");source(file.path(P,'config.R'));source(file.path(P,'core/input/helpers.R'));source(file.path(P,'core/definitions/fixed_effects.R'))
base<-Sys.getenv("PD_RUN_ROOT");source(file.path(base,'design.R'))
require_stage(file.path(out,'scores'));stage<-file.path(out,'evaluation');start_stage(stage)
d<-readRDS(file.path(out,'eligibility/eligible_data.rds'));s<-readRDS(file.path(out,'scores/transported_scores.rds'));z<-d$participants;stopifnot(identical(s$eid,z$eid));codes<-d$codes
members<-fread(file.path(base,'selected_pooled_class_members.tsv'),data.table=FALSE);panels<-unique(members$panel_indicator);stopifnot(length(panels)>0)
med<-fread(file.path(out,'baseline_medication_fields.tsv'),colClasses='character');med<-med[match(z$eid,med$eid)];stopifnot(identical(med$eid,z$eid))
cols<-grep('^20003-0[.]',names(med),value=TRUE);stopifnot(length(cols)>0)
V<-as.matrix(med[,..cols]);suppressWarnings(storage.mode(V)<-'double')
M<-matrix(0,nrow(z),length(panels),dimnames=list(z$eid,panels))
for(k in which(grepl('^med_[0-9]+$',panels)))M[,k]<-rowSums(V==as.numeric(sub('^med_','',panels[k])),na.rm=TRUE)>0
derived<-fread(file.path(out,'derived_medication_exposures.tsv'),colClasses=list(character='eid'));derived<-derived[match(z$eid,derived$eid)];stopifnot(identical(derived$eid,z$eid));extra<-panels[!grepl('^med_[0-9]+$',panels)];stopifnot(all(extra%in%names(derived)));M[,extra]<-as.matrix(derived[,..extra])
wbi<-match(d$training_ids,z$eid);stopifnot(!anyNA(wbi));aa<-list(eid=z$eid,C=canonical_fixed_effect_design(z),M=M,codes=codes)
Cby<-lapply(codes,function(cd)expanded_design(aa,members,cd,fit_rows=wbi)$C);names(Cby)<-codes
# Prove that reconstruction of medication classes, age2 and canonical terms matches primary WB data.
checks<-rbindlist(lapply(codes,function(cd){o<-readRDS(file.path(base,'04_prediction/primary/crossfit/model_inputs',cd,'baseline_incident_C0_C10.rds'));C<-Cby[[cd]];stopifnot(identical(as.character(o$eid),as.character(d$training_ids)),setequal(colnames(C),colnames(o$C)));data.table(code=cd,max_WB_design_error=max(abs(C[wbi,colnames(o$C),drop=FALSE]-o$C)))}));stopifnot(max(checks$max_WB_design_error)<1e-9);fwrite(checks,file.path(stage,'WB_expanded_design_reproduction.tsv'),sep='\t')
fwrite(data.table(eid=z$eid,group=z$group,n_reported_baseline_drug_codes=rowSums(is.finite(V)&V>0),all_20003_fields_missing=rowSums(is.finite(V))==0),file.path(stage,'medication_observation_audit.tsv.gz'),sep='\t')
counts<-fread(file.path(out,'eligibility/disease_event_counts.tsv'));wbweight<-setNames(colSums(d$Y[wbi,,drop=FALSE]),codes)
wbmult<-setNames(vapply(codes,function(cd)readRDS(file.path(base,'04_prediction/primary/crossfit/model_inputs',cd,'baseline_incident_C0_C10.rds'))$liability_scale,numeric(1)),codes)
result<-list();scale_audit<-list()
for(g in primary_groups){
 j<-which(z$group==g);zz<-z[j];Y<-d$Y[j,,drop=FALSE];C<-subset_design(Cby,j)
 bl<-s$BLUP_FE[j,,drop=FALSE];cz<-matrix(NA_real_,length(j),length(codes),dimnames=list(zz$eid,codes));cz[,colnames(s$CZ)]<-s$CZ[j,,drop=FALSE]
 mt<-compute_all_metrics(Y,bl,C);mc<-compute_all_metrics(Y,cz,C)
 # The primary figure uses the complete expanded-WB multiplier unchanged in all populations.
 # Group-specific latent-liability calibration is not estimated in this rerun.
 nominal<-setNames(rep(NA_real_,length(codes)),codes)
 if(g=='White_British_22006')nominal<-wbmult/mt$adjustment
 info<-data.table(group=g,code=codes,nominal_scale=nominal,calibration_status=if(g=='White_British_22006')'saved_WB_all_fixed_effects_calibration' else 'shared_WB_reference_only_group_specific_not_estimated',fit_converged=g=='White_British_22006',hessian_condition=NA_real_,n_calibration_parameters=vapply(C,ncol,integer(1)),shared_WB_nominal_scale=NA_real_,liability_multiplier=if(g=='White_British_22006')wbmult else NA_real_)
 for(m in c('BLUP_FE','CZ')){
 met<-if(m=='BLUP_FE')mt else mc;tt<-merge(counts[group==g],info,by=c('group','code'),all.x=TRUE,sort=FALSE)
 tt[,`:=`(model=m,observed_r=met$r[code],R2_observed=met$r2[code],phenotype_variance_adjustment=met$adjustment[code],WB_incident_weight=wbweight[code],metric=metric_definition)]
 tt[estimable==FALSE,`:=`(observed_r=NA_real_,R2_observed=NA_real_)];tt[,R2_liability:=R2_observed*liability_multiplier];tt[,shared_WB_calibration_multiplier:=wbmult[code]];tt[,R2_liability_shared_WB_sensitivity:=R2_observed*shared_WB_calibration_multiplier]
 if(m=='CZ')tt[!code%in%colnames(s$CZ),`:=`(estimable=FALSE,exclusion_reason='not_in_frozen_26_CZ_disease_set',R2_observed=NA_real_,R2_liability=NA_real_,R2_liability_shared_WB_sensitivity=NA_real_)]
 tt[,liability_primary_estimable:=estimable & is.finite(R2_liability) & calibration_status=='saved_WB_all_fixed_effects_calibration'];result[[paste(g,m)]]<-tt
 }
 saveRDS(list(group=g,eid=zz$eid,Y=Y,BLUP_FE=bl,CZ=cz,C=C,nominal_scale=nominal,shared_WB_multiplier=wbmult,WB_incident_weight=wbweight,eligibility=counts[group==g],scale_info=info,nonprioritized=is.na(zz$PPP_prioritized)|zz$PPP_prioritized!=1),file.path(stage,paste0(g,'.rds')),compress=FALSE);scale_audit[[g]]<-info
}
fwrite(rbindlist(result),file.path(stage,'disease_point_estimates.tsv'),sep='\t');fwrite(rbindlist(scale_audit),file.path(stage,'calibration_audit.tsv'),sep='\t')
wb<-rbindlist(result)[group=='White_British_22006'&model=='BLUP_FE'];check<-rbindlist(lapply(codes,function(cd){ref<-fread(file.path(base,'04_prediction/primary/crossfit/fits',cd,'summary.tsv'))[method=='hybrid_selected_k'];data.table(code=cd,error=wb[wb$code==cd]$R2_liability-ref$R2_liability)}));stopifnot(max(abs(check$error))<1e-8);fwrite(check,file.path(stage,'WB_metric_reproduction.tsv'),sep='\t')
writeLines(c('Frozen original population definitions, original eligibility and 125 disease outcomes reused.','Expanded disease-specific evaluation covariates reconstructed from baseline field 20003 plus the exact primary self-report-or-GP180 derivations for selected antihypertensive and metformin indicators; all WB design matrices must reproduce exactly. No reported code denotes no recorded exposure, not proof of non-use; missing-field audit retained.','Primary liability comparison uses the complete new disease-specific WB multiplier unchanged across populations, as requested for the earlier figure; no group-specific calibration claim.','Published CZ scores and original mapping frozen; external historical CZ training overlap remains unknown.','Bootstrap refits disease-specific covariate projections, with frozen predictors, inclusion sets and reference multipliers.'),file.path(stage,'PROVENANCE.txt'));finish_stage(stage)
