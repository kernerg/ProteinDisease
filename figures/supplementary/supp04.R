#!/usr/bin/env Rscript
args <- commandArgs(TRUE)
stopifnot(length(args)==2L)
input <- args[1]
out <- args[2]
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(scales); library(patchwork)})
P <- fread(file.path(input,'R.tsv'))[replicate==0]
C <- fread(file.path(input,'C.tsv'))
examples <- fread(file.path(input,'examples.tsv'))
BS <- fread(file.path(input,'BS.tsv'))
stopifnot(nrow(C)==125L,uniqueN(C$code)==125L,nrow(P)==125L,all(C$n_incident>0L),nrow(BS)==4L)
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
labels <- c(riskset_univariate='Exclude prevalent cases',
            unaware_transform='Covariate-unaware transform',
            age_only_transform='Age-only transform',
            non_medication_PDV='Non-medication covariates*',
            no_covariate_PDV='No covariates*',
            PSD_constrained='PSD-constrained components')
new <- rbindlist(lapply(c('non_medication_PDV','no_covariate_PDV'),function(k)
  data.table(method=k,difference=weighted.mean(C[[k]]-C$default_PDV,C$n_incident),SE=NA_real_,p=NA_real_)))
BS <- rbindlist(list(BS[,.(method,difference,SE,p)],new))
BS[,label:=factor(labels[method],levels=rev(unname(labels)))]
plots[[6]] <- ggplot(BS,aes(label,difference)) +
  geom_col(fill='#8655A2',width=.6) +
  geom_errorbar(data=BS[is.finite(SE)],aes(ymin=difference-1.96*SE,ymax=difference+1.96*SE),width=.15) +
  geom_hline(yintercept=0,linetype='dashed') + coord_flip() +
  scale_y_continuous(labels=label_percent(accuracy=.1)) +
  labs(x=NULL,y='Paired change in weighted mean PDV',
       caption='* Point estimates. Paired jackknife intervals unavailable.') +
  theme_bw(base_size=11)
E<-melt(examples,id.vars=c('code','disease'),measure.vars=c('no_covariate_PDV','non_medication_PDV','default_PDV'),variable.name='design',value.name='PDV')
E[,design:=factor(design,levels=c('no_covariate_PDV','non_medication_PDV','default_PDV'),labels=c('No covariates','Non-medication covariates','+ Targeted medication'))]
plots[[7]]<-ggplot(E,aes(design,PDV,group=code))+geom_line(color='grey70')+geom_point(color='#8655A2',size=2.5)+facet_wrap(~disease,nrow=2)+
 scale_y_continuous(labels=label_percent())+labs(x=NULL,y='Liability-scale PDV')+theme_bw(base_size=10)+theme(panel.grid.minor=element_blank(),axis.text.x=element_text(angle=25,hjust=1),strip.background=element_blank())
FIG<-wrap_plots(A=plots[[1]],B=plots[[2]],C=plots[[3]],D=plots[[4]],E=plots[[5]],F=plots[[6]],G=plots[[7]],design='AB\nCD\nEF\nGG')+plot_annotation(tag_levels='a')
ggsave(file.path(out,'SuppFig04_PDV_robustness.pdf'),FIG,width=14,height=17,device=grDevices::pdf,bg='white')
fwrite(BS,file.path(out,'SuppFig04_panel_f.tsv'),sep='\t')
print(BS[is.na(SE),.(method,change_pp=100*difference)])
