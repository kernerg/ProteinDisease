# Build the five modality facets from the 18 weighted component estimates.
T[,facet:=factor(component,levels=modalities)]
T[,fit_display:=ifelse(model==component,'Single',ifelse(model=='full','Full',
  ifelse(component!='protein','+P',c(protein_snp='+G',protein_icd='+D',protein_metabolomics='+M',protein_treatment='+T')[model])))]
T[,fit_display:=factor(fit_display,levels=bar_order)]
T[,model_class:=factor(ifelse(model==component,'Single modality',ifelse(model=='full','Full P+G+D+M+T','Pairwise')),
  levels=c('Single modality','Pairwise','Full P+G+D+M+T'))]
has_se <- 'jackknife_se' %in% names(T)
limits <- if (has_se) range(0,T$mean_liability-T$jackknife_se,
                            (T$mean_liability+T$jackknife_se)*1.08) else
  c(0,max(T$mean_liability)*1.16)
pB <- ggplot(T,aes(fit_display,mean_liability,fill=facet,alpha=model_class)) +
  geom_col(width=.7,color='#4D4D4D',linewidth=.35) +
  (if (has_se) geom_errorbar(aes(ymin=mean_liability-jackknife_se,
                                ymax=mean_liability+jackknife_se),
                             width=.19,colour='#262626',alpha=1,linewidth=.4,
                             show.legend=FALSE)) +
  facet_grid(~facet,scales='free_x',space='free_x',switch='x',
    labeller=as_labeller(c(protein='Proteins',snp='Common SNPs',icd='Disease history',metabolomics='Metabolomics',treatment='Additional medication use'))) +
  scale_fill_manual(values=colors,labels=c('Protein','SNPs','History','Metabolomics','Treatment'),name=NULL) +
  scale_alpha_manual(values=c(.55,.78,1),name=NULL) +
  scale_y_continuous(labels=label_percent(accuracy=1),limits=limits,expand=expansion(mult=c(0,.01))) +
  labs(x=NULL,y='Liability component',tag='b') + base +
  theme(strip.background=element_blank(),strip.text=element_text(face='bold',size=9),
        strip.placement='outside',axis.text.x=element_text(size=9,angle=35,hjust=1)) +
  guides(alpha=guide_legend(order=1,override.aes=list(fill='grey45')),fill='none')
