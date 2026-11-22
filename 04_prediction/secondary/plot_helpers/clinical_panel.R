# Fig4c: baseline-only versus baseline+protein; paired open/filled circles.
fnew<-file.path(SRC_DIR,'clinical_prediction.tsv')
C<-fread(fnew);stopifnot(nrow(C)==26L,!anyDuplicated(C$code),all(is.finite(C$q)))
C<-attach_highlights(C,H)
if(exists('P')&&'description'%in%names(P)){dd<-unique(P[,.(code,description)]);C<-merge(C,dd,by='code',all.x=TRUE)}
if(!'description'%in%names(C))C[,description:=code]
C[,label:=main_disease_label(code,description)]
C[,plot_color:=ifelse(is_highlight%in%TRUE,highlight_color,MAIN_COLORS[['protein']])]
wm<-function(v)sum(C$n_incident*v)/sum(C$n_incident)
A<-data.table(code='weighted_average',label='Weighted average',baseline=wm(C$baseline),baseline_sparse=wm(C$baseline_sparse),baseline_HYBRID=wm(C$baseline_HYBRID),plot_color='#18202B',is_highlight=FALSE,q=NA_real_)
Q<-rbindlist(list(C,A),fill=TRUE)
Q[,`:=`(xx=pmin(1,pmax(0,baseline)),ys=pmin(1,pmax(0,baseline_sparse)),yh=pmin(1,pmax(0,baseline_HYBRID)))]
Z<-rbindlist(list(Q[,.(code,xx,y=ys,plot_color,method='Clinical + CZ')],Q[,.(code,xx,y=yh,plot_color,method='Clinical + BLUP+FE')]))
Z[,method:=factor(method,levels=c('Clinical + CZ','Clinical + BLUP+FE'))]
Z[,`:=`(text='',nx=0,ny=0)]
# Repulsion includes every plotted point, even those with an empty label.
for(cd in C[is_highlight%in%TRUE,code])Z[code==cd & method=='Clinical + BLUP+FE',text:=C[code==cd,highlight_label]]
Z[code=='weighted_average' & method=='Clinical + BLUP+FE',text:='Weighted average']
for(cd in c('E11','N40')){
 stopifnot(C[code==cd,baseline_sparse]>1,C[code==cd,baseline_HYBRID]>1,C[code==cd,delta]>0,C[code==cd,q]<.05)
 nm<-if(cd=='E11')'T2D'else'Prostatic hyperplasia'
 Z[code==cd & method=='Clinical + BLUP+FE',text:=paste0(nm,' (capped)\nBLUP+FE > CZ *')]
}
nudges<-data.table(code=c('E03','I10','N17','K76','J96','weighted_average','E11','N40'),nx=c(.08,.13,.15,.14,.17,.12,-.09,-.04),ny=c(.055,.04,.045,.055,-.065,-.055,.12,.12))
for(cd in nudges$code)Z[code==cd & method=='Clinical + BLUP+FE',`:=`(nx=nudges[code==cd,nx],ny=nudges[code==cd,ny])]
pD<-ggplot()+
 geom_abline(slope=1,intercept=0,linetype='dashed',color='#9CA5AB',linewidth=.45)+
 geom_segment(data=Q,aes(x=xx,xend=xx,y=ys,yend=yh,color=plot_color),linewidth=.45,alpha=.4)+
 geom_point(data=Z[method=='Clinical + CZ'],aes(xx,y,color=plot_color,shape=method),size=2.8,stroke=.8,fill='white')+
 geom_point(data=Z[method=='Clinical + BLUP+FE'],aes(xx,y,color=plot_color,shape=method),size=2.1,alpha=.95)+
 scale_color_identity()+scale_shape_manual(values=c('Clinical + CZ'=21,'Clinical + BLUP+FE'=16),name=NULL)+
 scale_x_continuous(labels=pct1,breaks=seq(0,1,.25),limits=c(0,1.08),expand=expansion(mult=c(.02,.02)))+
 scale_y_continuous(labels=pct1,breaks=seq(0,1,.25),limits=c(0,1.24),expand=expansion(mult=c(.02,.02)))+
 coord_fixed(clip='off')+
 labs(x=expression('Clinical-only liability-scale '*R^2),y=expression('Clinical + protein liability-scale '*R^2),caption=NULL)+
 main_figure_theme()+theme(legend.position='top',legend.direction='horizontal',legend.text=element_text(size=7.4),legend.key.size=grid::unit(.3,'cm'),panel.grid.major=element_line(color='#F0F0F0',linewidth=.3),plot.margin=margin(7,12,7,5))+
 guides(shape=guide_legend(nrow=1))+
 ggrepel::geom_text_repel(data=Z,aes(xx,y,label=text,color=plot_color),nudge_x=Z$nx,nudge_y=Z$ny,size=2.45,fontface='bold',seed=4341,box.padding=.4,point.padding=.3,min.segment.length=0,segment.size=.35,max.overlaps=Inf,max.time=3,max.iter=30000,xlim=c(.01,1.05),ylim=c(.025,1.22),arrow=grid::arrow(length=grid::unit(.055,'inches'),type='closed'))
pD<-main_panel_tag(pD,'c')
fwrite(C,file.path(TABLE_DIR,'Fig4c_baseline_augmented_liability.tsv'),sep='\t')
fwrite(Z,file.path(TABLE_DIR,'Fig4c_scatter_source_data.tsv'),sep='\t');fwrite(A,file.path(TABLE_DIR,'Fig4c_scatter_weighted_average.tsv'),sep='\t')
writeLines('d, Total prediction accuracy for clinical-only models (x axis) versus clinical plus published sparse protein scores (CZ; open circles) or clinical plus BLUP+FE (filled circles; y axis), across the same26 diseases. Vertical lines connect estimates for the same disease; the dashed line indicates equality with clinical-only prediction. The black pair shows incident-case-weighted means using the same diseases and weights. Highlight colors match other panels. Estimates are clipped to0-100% for visualization only; source values, averages and inference remain unbounded. T2D and prostatic hyperplasia have both combined estimates above100%; the annotated BLUP+FE > CZ * indicates a positive paired difference at FDR<5% despite coincident display positions. Clinical variables are age, sex, BMI, smoking and alcohol status; effects were fitted within outer-training folds. Baseline-first residual protein score addition retains the native Hybrid coefficient and fits sparse scaling in training. Current total-score liability scaling remains an approximation. Conditional inference fixes fitted models and liability multipliers.',file.path(TABLE_DIR,'Fig4c_baseline_augmented_legend.txt'))
