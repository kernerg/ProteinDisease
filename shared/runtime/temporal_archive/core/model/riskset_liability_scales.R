# Preserve the current full-population target convention and expose sample-fraction sensitivity.
# Prevalent-case exclusion can bias the univariate model; these conversions do not remove that bias.
riskset_three_liability_scales <- function(cfg,code,eid=NULL,y=NULL){
 d<-readRDS(file.path(cfg$DISEASE_TRAIT_ROOT,paste0(code,'.rds')));keep<-d$C0==0
 expected_ids<-as.character(d$eid[keep]);expected_y<-as.numeric(d$C10[keep]-d$C0[keep])
 if(!is.null(eid)){j<-match(as.character(eid),expected_ids);if(anyNA(j)||anyDuplicated(eid)||length(eid)!=length(expected_ids))stop('Risk-set cohort differs from canonical SourceData; calibrate this cohort explicitly');if(!identical(as.numeric(y),expected_y[j]))stop('Risk-set phenotype differs from SourceData')}
 sc<-data.table::fread(file.path(cfg$LIABILITY_TRANSFORM_SCALE_ROOT,code,'liability_scales.tsv'))[interval==cfg$PRIMARY_INTERVAL]
 stopifnot(nrow(sc)==3,all(sc$scale_valid));pfull<-mean(d$C10-d$C0);prisk<-mean(expected_y);stopifnot(pfull>0,pfull<1,prisk>0,prisk<1)
 sc[,`:=`(code=code,n_population=length(d$eid),n_riskset=length(expected_ids),population_sample_fraction=pfull,riskset_sample_fraction=prisk,
  population_target_scale=scale,sample_fraction_adjusted_candidate=scale*pfull*(1-pfull)/(prisk*(1-prisk)),
  conversion_convention='full-population incident-contrast scale, preserving current secondary convention',
  limitation='prevalent exclusion model bias is not corrected; sample-fraction-adjusted candidate requires simulation validation')]
 sc
}
