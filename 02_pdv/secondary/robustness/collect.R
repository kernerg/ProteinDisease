suppressPackageStartupMessages({library(data.table);library(ggplot2);library(scales);library(patchwork)})
root<-'02_pdv/secondary/robustness'
point_only<-identical(Sys.getenv('SECONDARY_POINT_ONLY'),'1')
codes<-readLines('fold_jobs/codes.txt');stopifnot(length(codes)==125L)
need<-CJ(code=codes,replicate=if(point_only)0L else 0:50)
need[,path:=file.path(root,'results',sprintf('%s_%02d.tsv',code,replicate))]
fwrite(need[!file.exists(path)],file.path(root,'missing.tsv'),sep='\t')
stopifnot(all(file.exists(need$path)))
R<-rbindlist(lapply(need$path,fread),fill=TRUE);stopifnot(nrow(R)==if(point_only)125L else 6375L,!anyDuplicated(R[,.(code,replicate)]))
# Primary point estimates/uncertainty are reused from the completed default
# pipeline; refits are only a strict control and provide conditional AI errors.
R[,primary_refitted:=primary]
refse<-fread('02_pdv/primary/disease_summary.tsv');err<-abs(R$primary_control_difference)/refse$jackknife_se[match(R$code,refse$code)]
R[,reference_difference_over_JK_SE:=err]
R[,reference_review_flag:=!is.finite(err)|err>=.05|abs(primary_control_difference)>=.005]
fwrite(R[reference_review_flag==TRUE],file.path(root,'agreement_review_flags.tsv'),sep='\t')
drift<-R[,.(difference=weighted.mean(primary-primary_reference,n_incident)),by=replicate]
drift[,review_flag:=abs(difference)>=.05*fread('02_pdv/primary/weighted_summary.tsv')$jackknife_se]
fwrite(drift,file.path(root,'weighted_reference_drift_audit.tsv'),sep='\t')
# Paired secondary differences use the common refitted unbounded comparator.
# Saved primary results remain unchanged; numerical agreement is audited.
metrics<-c('primary','unaware_transform','age_only_transform','PSD_constrained','riskset_univariate')
stopifnot(all(is.finite(as.matrix(R[,..metrics]))))
L<-melt(R,id.vars=c('code','replicate','n_incident'),measure.vars=metrics,variable.name='method',value.name='PDV')
jk<-function(v){if(point_only && !length(v))return(NA_real_);stopifnot(length(v)==50L,all(is.finite(v)));sqrt(49/50*sum((v-mean(v))^2))}
W<-L[,.(PDV=weighted.mean(PDV,n_incident)),by=.(replicate,method)]
S<-W[,.(estimate=PDV[replicate==0],SE=jk(PDV[replicate>0])),by=method]
if(point_only)S[method=='primary',SE:=fread('02_pdv/primary/weighted_summary.tsv')$jackknife_se]
B<-merge(L[method!='primary'],L[method=='primary',.(code,replicate,primary=PDV)],by=c('code','replicate'))
B[,difference:=PDV-primary]
WB<-B[,.(difference=weighted.mean(difference,n_incident)),by=.(replicate,method)]
BS<-WB[,.(difference=difference[replicate==0],SE=jk(difference[replicate>0])),by=method]
BS[,p:=2*pnorm(-abs(difference/SE))]
P<-R[replicate==0]
J<-fread('02_pdv/primary/disease_summary.tsv')[,.(code,primary_JK_SE=jackknife_se)]
P<-merge(P,J,by='code');stopifnot(nrow(P)==125L,all(is.finite(P$SE_analytical)))
w<-P$n_incident/sum(P$n_incident)
meanrow<-data.table(code='Weighted mean',SE_analytical=sqrt(sum((w*P$SE_analytical)^2)),primary_JK_SE=S[method=='primary',SE],primary=S[method=='primary',estimate])
# Reuse all three already completed covariate designs; do not refit them.
C<-fread('covariate_sensitivity/covariate_comparison_point_estimates.tsv')
stopifnot(nrow(C)==125L,uniqueN(C$code)==125L)
C<-merge(C,P[,.(code,primary)],by='code');fwrite(C[,.(code,default_PDV,primary,difference=primary-default_PDV)],file.path(root,'covariate_panel_reference_audit.tsv'),sep='\t')
C[,primary:=NULL]
CS<-rbindlist(lapply(c('no_covariate_PDV','non_medication_PDV','default_PDV'),function(k)data.table(method=k,estimate=weighted.mean(C[[k]],C$n_incident),N=125L)))
# Prespecified examples, not post hoc claims about individual covariates.
examples<-C[code%in%c('E11','E66','F10','J44','I10','N18')]
examples[,disease:=c(E11='Type 2 diabetes',E66='Obesity',F10='Alcohol-related disorders',J44='COPD',I10='Hypertension',N18='Chronic kidney disease')[code]]
examples[,`:=`(change_nonmed_vs_none=non_medication_PDV-no_covariate_PDV,change_targeted_vs_nonmed=default_PDV-non_medication_PDV)]
plots<-list()
compare<-function(y,ylab){
 ggplot(P,aes(primary,.data[[y]]))+geom_abline(slope=1,intercept=0,linetype='dashed',color='grey50')+
 geom_point(color='#8655A2',size=1.8,alpha=.75)+scale_x_continuous(labels=label_percent())+scale_y_continuous(labels=label_percent())+
 labs(x='PDV: current default model',y=ylab)+theme_bw(base_size=11)+theme(panel.grid.minor=element_blank())
}
plots[[1]]<-compare('riskset_univariate','PDV: excluding prevalent cases')
plots[[2]]<-compare('unaware_transform','PDV: covariate-unaware transform')
plots[[3]]<-compare('age_only_transform','PDV: age-only transform')
D<-melt(C,id.vars=c('code','N','n_incident','default_PDV'),measure.vars=c('non_medication_PDV','no_covariate_PDV'),variable.name='design',value.name='alternative')
D[,design:=factor(design,levels=c('non_medication_PDV','no_covariate_PDV'),labels=c('Non-medication covariates','No covariates (intercept only)'))]
plots[[4]]<-ggplot(D,aes(default_PDV,alternative))+geom_abline(slope=1,intercept=0,linetype='dashed',color='grey50')+
 geom_point(color='#8655A2',size=1.8,alpha=.75)+facet_wrap(~design,nrow=1,scales='free')+
 scale_x_continuous(labels=label_percent())+scale_y_continuous(labels=label_percent())+
 labs(x='PDV: current default model',y='PDV: alternative covariates')+theme_bw(base_size=11)+theme(panel.grid.minor=element_blank(),strip.background=element_blank())
plots[[5]]<-compare('PSD_constrained','PDV: PSD-constrained components')
labels<-c(riskset_univariate='Exclude prevalent cases',unaware_transform='Covariate-unaware transform',age_only_transform='Age-only transform',PSD_constrained='PSD-constrained components')
BS[,label:=factor(labels[as.character(method)],levels=rev(unname(labels)))]
plots[[6]]<-ggplot(BS,aes(label,difference))+geom_col(fill='#8655A2',width=.6)+geom_errorbar(aes(ymin=difference-1.96*SE,ymax=difference+1.96*SE),width=.15)+
 geom_hline(yintercept=0,linetype='dashed')+coord_flip()+scale_y_continuous(labels=label_percent(accuracy=.1))+
 labs(x=NULL,y='Paired change in weighted mean PDV')+theme_bw(base_size=11)
E<-melt(examples,id.vars=c('code','disease'),measure.vars=c('no_covariate_PDV','non_medication_PDV','default_PDV'),variable.name='design',value.name='PDV')
E[,design:=factor(design,levels=c('no_covariate_PDV','non_medication_PDV','default_PDV'),labels=c('No covariates','Non-medication covariates','+ Targeted medication'))]
plots[[7]]<-ggplot(E,aes(design,PDV,group=code))+geom_line(color='grey70')+geom_point(color='#8655A2',size=2.5)+facet_wrap(~disease,nrow=2)+
 scale_y_continuous(labels=label_percent())+labs(x=NULL,y='Liability-scale PDV')+theme_bw(base_size=10)+theme(panel.grid.minor=element_blank(),axis.text.x=element_text(angle=25,hjust=1),strip.background=element_blank())
FIG<-wrap_plots(A=plots[[1]],B=plots[[2]],C=plots[[3]],D=plots[[4]],E=plots[[5]],F=plots[[6]],G=plots[[7]],design='AB\nCD\nEF\nGG')+plot_annotation(tag_levels='a')
out<-file.path(root,'figures');dir.create(file.path(out,'tables'),recursive=TRUE,showWarnings=FALSE)
ggsave(file.path(out,'SuppFig4_PDV_robustness.pdf'),FIG,width=14,height=17,device=cairo_pdf,bg='white')
ggsave(file.path(out,'SuppFig4_PDV_robustness.png'),FIG,width=14,height=17,dpi=250,bg='white')
# All 125 disease errors plus one aggregate; same design and calibration.
SEdata<-rbindlist(list(P[,.(code,SE_analytical,SE_jackknife=primary_JK_SE)],meanrow[,.(code,SE_analytical,SE_jackknife=primary_JK_SE)]))
SEdata[,type:=ifelse(code=='Weighted mean','Weighted mean','Disease')]
lim<-1.08*max(SEdata$SE_analytical,SEdata$SE_jackknife)
pse<-ggplot(SEdata[type=='Disease'],aes(SE_analytical,SE_jackknife))+geom_abline(slope=1,intercept=0,linetype='dashed',color='grey60')+
 geom_point(color='#3479AD',size=2.3,alpha=.7)+geom_point(data=SEdata[type=='Weighted mean'],shape=23,fill='#E59216',color='#9B5900',size=4.3)+
 scale_x_continuous(labels=label_percent(accuracy=.1))+scale_y_continuous(labels=label_percent(accuracy=.1))+
 coord_equal(xlim=c(0,lim),ylim=c(0,lim),clip='off')+labs(x='Analytical REML s.e. (%)',y='Participant-jackknife s.e. (%)')+theme_classic(base_size=12)
# Inset magnifies the same aggregate observation, not an additional point.
mr<-SEdata[type=='Weighted mean'];top<-max(.01,1.8*mr$SE_analytical,1.8*mr$SE_jackknife)
ins<-ggplot(mr,aes(SE_analytical,SE_jackknife))+geom_abline(slope=1,intercept=0,linetype='dashed',color='grey60')+
 geom_point(shape=23,fill='#E59216',color='#9B5900',size=4)+
 annotate('text',x=top*.48,y=top*.85,label='Weighted mean',size=3,color='#9B5900')+
 coord_equal(xlim=c(0,top),ylim=c(0,top),expand=FALSE)+scale_x_continuous(labels=label_percent(accuracy=.1),breaks=c(0,top/2,top))+
 scale_y_continuous(labels=label_percent(accuracy=.1),breaks=c(0,top/2,top))+labs(x=NULL,y=NULL)+theme_classic(base_size=9)+theme(plot.background=element_rect(fill='white',color='grey75'))
pse<-pse+annotation_custom(ggplotGrob(ins),xmin=.50*lim,xmax=.95*lim,ymin=.04*lim,ymax=.49*lim)
ggsave(file.path(out,'SuppFig_PDV_SE_comparison.pdf'),pse,width=7.5,height=7,device=cairo_pdf,bg='white')
ggsave(file.path(out,'SuppFig_PDV_SE_comparison.png'),pse,width=7.5,height=7,dpi=300,bg='white')
for(k in c('R','S','BS','C','CS','examples','SEdata'))fwrite(get(k),file.path(out,'tables',paste0(k,'.tsv')),sep='\t')
writeLines(c('All panels use expanded disease-specific covariates unless explicitly labelled otherwise.',
'Historical-reference agreement flags are retained in the audit and do not exclude otherwise valid model fits. Primary results are not overwritten. Figures are drafts for review of the complete secondary estimates.',
if(point_only)'POINT-ESTIMATE UPDATE: new paired-secondary confidence intervals and p values are pending. No old-design uncertainties are reused. Analytical-versus-jackknife errors are complete because primary expanded jackknife results already exist.' else 'All shared participant-jackknife secondary refits are complete.',
'Supplementary Figure 4: a, exclusion of prevalent cases; b-c, changes to liability calibration only with expanded residualization held fixed; d, existing matched covariate-set comparison with design-specific calibration; e, PSD component constraints; f, paired changes in weighted means with 95% shared-participant-jackknife intervals; g, prespecified examples from the existing three-way covariate comparison.',
'In d and g the original non-medication analysis omits age squared, as permitted; current default includes age squared and selected targeted-medication classes. No individual covariate or drug is isolated. T2D illustrates the entire targeted-treatment block, not metformin alone. Changes represent conditional estimands, not identified causal effects.',
'All 125 diseases use shared participant-deletion groups. Covariates are subset and age-squared centering recomputed per deletion. Liability calibration and incident-case weights follow matching deletions. The protein-panel-size secondary analysis is retained from the prior design as an approximation and is not regenerated here.',
'Supplementary analytical-vs-jackknife plot: 125 diseases and one incident-case-weighted mean. Analytical errors use the canonical average-information calculation with liability calibration held fixed. The mean analytical error assumes independent diseases; shared participant jackknife allows cross-disease dependence and recalibrates liability. The inset repeats the aggregate point at a larger scale.'),file.path(out,'tables','LEGENDS_AND_PROVENANCE.txt'))
writeLines(if(point_only)'All 125 point estimates complete; secondary paired uncertainty pending; analytical-versus-jackknife comparison complete' else 'All 6375 expanded-design secondary fits complete; figures rendered for review',file.path(root,'READY_FOR_REVIEW'))
print(S);print(BS);print(examples[code=='E11'])
