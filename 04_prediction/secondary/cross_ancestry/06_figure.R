#!/usr/bin/env Rscript
# Aggregate-only reproduction; user-selected shared WB liability calibration.
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
a<-commandArgs(TRUE);tables<-a[1];dest<-a[2];dir.create(dest,recursive=TRUE,showWarnings=FALSE)
prior<-list.files(dest,pattern='^SuppFig_cross_ancestry_transportability',full.names=TRUE)
if(length(prior)){
 archive<-file.path(dest,'previous_versions',format(Sys.time(),'%Y%m%d_%H%M%OS6'))
 dir.create(archive,recursive=TRUE);stopifnot(all(file.copy(prior,archive,overwrite=FALSE)))
}
A<-fread(file.path(tables,'SuppTable_cross_ancestry_aggregate_results.tsv'))
groups<-c('White_British_22006','Non_British_European','South_Asian','African')
lab<-c(White_British_22006='White British',Non_British_European='Non-British European',South_Asian='South Asian',African='African')
D<-A[comparison_id%in%c('common_all_four_populations','matched_CZ_common_all_four_populations') & scale%in%c('observed','liability_shared_WB_sensitivity')]
stopifnot(nrow(D)==24L,all(is.finite(D$estimate)),all(D$n_valid==1000L))
D[,block:=fifelse(comparison_id=='common_all_four_populations',1L,2L)]
D[,panel:=factor(fifelse(scale=='observed','a  Observed scale','b  Liability scale: shared WB transform'),levels=c('a  Observed scale','b  Liability scale: shared WB transform'))]
D[,ybase:=9L-((block-1L)*4L+match(group,groups))]
D[,ypos:=ybase+fifelse(block==1L,0,fifelse(model=='BLUP_FE',.12,-.12))]
D[,figure_calibration:=fifelse(scale=='observed','None','Disease-specific full WB multiplier, identical across populations')]
D[,figure_role:='Primary two-scale figure, revised at user request']
L<-unique(D[,.(block,group,ybase,eligible_N,n_diseases,sum_disease_incident_events)])[order(ybase)]
L[,label:=paste0(lab[group],'  |  ',n_diseases,' diseases\nN = ',format(eligible_N,big.mark=','),'; events = ',format(sum_disease_incident_events,big.mark=','))]
p<-ggplot(D,aes(x=estimate*100,y=ypos,color=model,shape=model))+
 geom_hline(yintercept=4.5,color='grey75',linewidth=.35)+
 geom_errorbar(aes(xmin=lower*100,xmax=upper*100),orientation='y',width=.13,linewidth=.45)+
 geom_point(size=2.4)+facet_grid(.~panel,scales='free_x')+
 scale_y_continuous(breaks=L$ybase,labels=L$label,limits=c(.5,8.5),expand=expansion(mult=0))+
 scale_color_manual(values=c(BLUP_FE='#256B96',CZ='#CA7654'),labels=c(BLUP_FE='BLUP+FE',CZ='CZ'))+
 scale_shape_manual(values=c(BLUP_FE=16,CZ=17),labels=c(BLUP_FE='BLUP+FE',CZ='CZ'))+
 labs(x=expression('Incident-case-weighted '*R^2*' (%)'),y=NULL,color=NULL,shape=NULL,
 title='Cross-population evaluation of frozen protein scores',
 subtitle='Top: common diseases, BLUP+FE. Bottom: common CZ-matched diseases, both methods.',
 caption=paste('Same disease sets and frozen White British incident-case weights in both panels and all populations.',
 'Liability panel: each disease uses its complete WB liability multiplier unchanged in every population and for both scores.',
 'Bars: 95% percentile intervals from 1,000 shared participant bootstrap draws; disease-specific expanded covariate adjustment refitted.',
 'Intervals condition on frozen prediction models and WB calibration; training and calibration-estimation uncertainty excluded.',
 'WB predictions are out-of-fold; target BLUP+FE averages five frozen models. Events sum diagnoses across displayed diseases.',
 'Populations follow Hujoel et al. (2022) self-report / British-PC definitions. CZ original-training overlap cannot be verified.',sep='\n'))+
 theme_minimal(base_size=10)+theme(panel.grid.major.y=element_blank(),panel.grid.minor=element_blank(),strip.text=element_text(face='bold',size=10),legend.position='top',plot.title=element_text(face='bold',size=13),plot.subtitle=element_text(size=9),plot.caption=element_text(hjust=0,size=8),axis.text.y=element_text(size=9),panel.spacing=grid::unit(1.1,'lines'))
ggsave(file.path(dest,'SuppFig_cross_ancestry_transportability.pdf'),p,width=12,height=8.5,device=cairo_pdf)
ggsave(file.path(dest,'SuppFig_cross_ancestry_transportability.png'),p,width=12,height=8.5,dpi=200,bg='white')
fwrite(D,file.path(dest,'SuppFig_cross_ancestry_transportability_source.tsv'),sep='\t')
writeLines(c('Population definitions: Hujoel et al., Cell Genomics 2022, DOI 10.1016/j.xgen.2022.100152, STAR Methods e3. These are self-report / British-PC populations, not equivalent genetically inferred clusters.',
 'Panels a and b show observed-scale and shared-WB-calibrated liability-scale R2, respectively. Each panel contains a common-disease BLUP+FE comparison above and a common matched BLUP+FE/CZ comparison below. Disease inclusion and frozen WB incident-case weights are identical between populations, methods within a comparison, and scales.',
 'For disease d and population g, R2_liability(g,d) = R2_observed(g,d) * M_WB(d). M_WB is the complete expanded-covariate-aware WB multiplier: nominal temporal-threshold scale times WB residual outcome variance divided by WB binary outcome variance. Neither its nominal scale nor its variance normalization is re-estimated in target populations. The same multiplier is applied to BLUP+FE and CZ. Scaling precedes across-disease averaging.',
 'This is a shared WB reference calibration, selected by the user for the primary figure. It assumes that the WB liability mapping is appropriate for interpreting target results; it is not a validation of ancestry-specific latent liability or group-specific calibration. Legacy aggregate-table scale key liability_shared_WB_sensitivity identifies the exact underlying estimates and is retained for provenance.',
 'Confidence intervals are percentile intervals from 1000 participant bootstrap draws within each population. Draws are shared across diseases and scores. Disease-specific expanded covariate adjustment is refitted in each draw; disease sets, WB disease weights, protein models, preprocessing and the complete WB liability multiplier are held fixed. Intervals exclude training and WB calibration-estimation uncertainty.',
 'Eligibility: at least 20 incident cases, 20 nonincident participants, and 100 participants in each population. Cases are target-only incident C10-C0 events after the 183-day washout through 10 years. Disease-event totals count diagnoses, not unique people.',
 'Target BLUP+FE averages five frozen outer-training models; WB has original OOF predictions. No target outcomes entered predictor fitting, selection or preprocessing. Published CZ fitting IDs are unavailable, so CZ is a frozen-score benchmark with unverified historical training overlap.',
 'Group-specific calibration diagnostics and legacy sensitivities remain in supplementary tables. Undefined estimates are not replaced by zero; numerical estimates and bootstrap intervals are not clipped.'),file.path(dest,'SuppFig_cross_ancestry_transportability_legend.txt'))
