# Fig4c: baseline-only versus baseline+protein; paired open/filled circles.
fnew<-file.path(SRC_DIR,'clinical_prediction.tsv')
C<-fread(fnew);stopifnot(nrow(C)==26L,!anyDuplicated(C$code),all(is.finite(C$baseline)),all(is.finite(C$baseline_sparse)),all(is.finite(C$baseline_HYBRID)))
C<-attach_highlights(C,H)
if(exists('P')&&'description'%in%names(P)){dd<-unique(P[,.(code,description)]);C<-merge(C,dd,by='code',all.x=TRUE)}
if(!'description'%in%names(C))C[,description:=code]
C[,label:=main_disease_label(code,description)]
C[,plot_color:=ifelse(is_highlight%in%TRUE,highlight_color,MAIN_COLORS[['protein']])]
wm<-function(v)sum(C$n_incident*v)/sum(C$n_incident)
A<-data.table(code='weighted_average',label='Weighted average',baseline=wm(C$baseline),baseline_sparse=wm(C$baseline_sparse),baseline_HYBRID=wm(C$baseline_HYBRID),plot_color='#18202B',is_highlight=FALSE,q=NA_real_)
Q<-rbindlist(list(C,A),fill=TRUE)
Q[,`:=`(xx=pmin(1.5,pmax(0,baseline)),ys=pmin(1.5,pmax(0,baseline_sparse)),yh=pmin(1.5,pmax(0,baseline_HYBRID)))]
x_max <- max(1.08,max(Q$xx)+.08)
Z<-rbindlist(list(Q[,.(code,xx,y=ys,plot_color,method='Baseline + CZ')],Q[,.(code,xx,y=yh,plot_color,method='Baseline + BLUP+FE')]))
Z[,method:=factor(method,levels=c('Baseline + CZ','Baseline + BLUP+FE'))]
Z[,`:=`(text='',nx=0,ny=0)]
Z[,point_size:=ifelse(code=='weighted_average',ifelse(method=='Baseline + CZ',4.5,3.7),ifelse(method=='Baseline + CZ',2.8,2.1))]
Z[,text_size:=ifelse(code=='weighted_average',3.5,2.45)]
# Repulsion includes every plotted point, even those with an empty label.
for(cd in C[is_highlight%in%TRUE,code])Z[code==cd & method=='Baseline + BLUP+FE',text:=C[code==cd,highlight_label]]
Z[code=='weighted_average' & method=='Baseline + BLUP+FE',text:='Weighted average']
# Label T2D like the other reference diseases; leave prostatic hyperplasia unlabeled.
Z[code=='E11' & method=='Baseline + BLUP+FE',text:='T2D']
Z[code=='N40',text:='']
nudges<-data.table(code=c('E03','I10','N17','K76','J96','weighted_average','E11','N40'),nx=c(.08,.13,.15,.14,.17,.12,-.09,-.04),ny=c(.055,.04,.045,.055,-.065,-.08,.10,.10))
for(cd in nudges$code)Z[code==cd & method=='Baseline + BLUP+FE',`:=`(nx=nudges[code==cd,nx],ny=nudges[code==cd,ny])]
pD<-ggplot()+
 geom_abline(slope=1,intercept=0,linetype='dashed',color='#9CA5AB',linewidth=.45)+
 geom_segment(data=Q,aes(x=xx,xend=xx,y=ys,yend=yh,color=plot_color),linewidth=.45,alpha=.4)+
 geom_point(data=Z[method=='Baseline + CZ'],aes(xx,y,color=plot_color,shape=method,size=point_size),stroke=.8,fill='white')+
 geom_point(data=Z[method=='Baseline + BLUP+FE'],aes(xx,y,color=plot_color,shape=method,size=point_size),alpha=.95)+
 scale_color_identity()+scale_size_identity(guide='none')+scale_shape_manual(values=c('Baseline + CZ'=21,'Baseline + BLUP+FE'=16),name=NULL)+
 scale_x_continuous(labels=pct1,breaks=seq(0,1.5,.25),limits=c(0,x_max),expand=expansion(mult=c(.02,.02)))+
 scale_y_continuous(labels=pct1,breaks=seq(0,1.5,.25),limits=c(0,1.66),expand=expansion(mult=c(.02,.02)))+
 coord_cartesian(clip='off')+
 labs(x=expression(atop('Clinical/treatment baseline','liability-scale '*R^2)),y=expression(atop('Baseline + protein','liability-scale '*R^2)),caption=NULL)+
 main_figure_theme()+theme(legend.position='top',legend.direction='horizontal',legend.text=element_text(size=7.4),legend.key.size=grid::unit(.3,'cm'),panel.grid.major=element_line(color='#F0F0F0',linewidth=.3),plot.margin=margin(7,12,7,5))+
 guides(shape=guide_legend(nrow=1))+
 ggrepel::geom_text_repel(data=Z,aes(xx,y,label=text,color=plot_color,size=text_size),nudge_x=Z$nx,nudge_y=Z$ny,fontface='bold',seed=4341,box.padding=.4,point.padding=.3,min.segment.length=0,segment.size=.35,max.overlaps=Inf,max.time=3,max.iter=30000,xlim=c(.01,x_max-.03),ylim=c(.025,1.64),arrow=grid::arrow(length=grid::unit(.055,'inches'),type='closed'))
pD<-main_panel_tag(pD,'c')
fwrite(C,file.path(TABLE_DIR,'Fig4c_baseline_augmented_liability.tsv'),sep='\t')
fwrite(Z,file.path(TABLE_DIR,'Fig4c_scatter_source_data.tsv'),sep='\t');fwrite(A,file.path(TABLE_DIR,'Fig4c_scatter_weighted_average.tsv'),sep='\t')
writeLines('c, Total prediction accuracy for clinical-only models (x axis) versus clinical plus published sparse protein scores (CZ; open circles) or clinical plus BLUP+FE (filled circles; y axis), across the same26 diseases. Vertical lines connect estimates for the same disease; the dashed line indicates equality with clinical-only prediction. The black pair shows incident-case-weighted means using the same diseases and weights. Highlight colors match other panels. Estimates are clipped to0-150% for visualization only; source values, averages and inference remain unbounded. T2D and prostatic hyperplasia are displayed at their actual estimates below150%; T2D is labeled like the other reference diseases and prostatic hyperplasia is not labeled. No significance text is drawn beneath these points. The weighted-average label and both markers are enlarged. Clinical variables are age, sex, BMI, smoking and alcohol status; effects were fitted within outer-training folds. Baseline-first residual protein score addition retains the native Hybrid coefficient and fits sparse scaling in training. Current total-score liability scaling remains an approximation. Conditional inference fixes fitted models and liability multipliers.',file.path(TABLE_DIR,'Fig4c_baseline_augmented_legend.txt'))
