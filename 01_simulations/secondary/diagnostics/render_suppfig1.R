suppressPackageStartupMessages({library(data.table);library(ggplot2);library(scales);library(grid)})
args<-commandArgs(TRUE); OUT<-if(length(args))args[1] else 'output/supplementary_oct19'; META<-if(length(args)>1)args[2] else file.path(OUT,'source'); ROOT<-file.path(META,'data')
T<-file.path(ROOT,'tables'); OT<-file.path(OUT,'tables'); F<-file.path(OUT,'figures');dir.create(OT,recursive=TRUE,showWarnings=FALSE);dir.create(F,recursive=TRUE,showWarnings=FALSE)
read<-function(n)fread(file.path(T,n)); purple<-'#6A3D9A'; blue<-'#31859B'; grey<-'#8A959D'
h<-fread(file.path(META,'highlight_diseases.tsv'))
cols<-setNames(h$color,h$code)
th<-theme_classic(base_size=11)+theme(panel.grid.major=element_line(color='grey93',linewidth=.3),plot.title=element_text(size=12,face='bold'),plot.subtitle=element_text(size=9),legend.position='bottom',legend.text=element_text(size=9),plot.margin=margin(10,12,8,10),strip.background=element_blank(),strip.text=element_text(face='bold'))
pct<-function()scale_y_continuous(labels=label_percent(accuracy=.1)); px<-function()scale_x_continuous(labels=label_percent(accuracy=1))
save<-function(plots,name,title,caption,ncol=2,w=12,h=9){
 draw<-function(){grid.newpage();grid.text(title,x=.025,y=.985,just=c('left','top'),gp=gpar(fontsize=17,fontface='bold'));nr<-ceiling(length(plots)/ncol);pushViewport(viewport(x=.5,y=.51,width=.98,height=.88,layout=grid.layout(nr,ncol)));for(i in seq_along(plots)){p<-plots[[i]]+labs(tag=letters[i])+theme(plot.tag=element_text(face='bold',size=16));print(p,vp=viewport(layout.pos.row=ceiling(i/ncol),layout.pos.col=(i-1)%%ncol+1))};popViewport();grid.text(caption,x=.025,y=.025,just=c('left','bottom'),gp=gpar(fontsize=8.5))}
 pdf(file.path(F,paste0(name,'.pdf')),width=w,height=h);draw();dev.off();png(file.path(F,paste0(name,'.png')),width=w,height=h,units='in',res=180);draw();dev.off()
}
# 1: keep historical diagnostics explicit; final corrected rP uncertainty is Monte Carlo, not sampling coverage.
A<-read('ED1a_selection_induced_dependence.tsv');B<-read('ED1b_bivariate_vs_trivariate_PDV.tsv');C<-read('PDV_SE_calibration_by_generating_PDV.tsv');RP<-read('Fig2d_rP_corrected_replicates.tsv')
G<-RP[,.(n=.N,estimate=mean(estimate),mcse=sd(estimate)/sqrt(.N),SD=sd(estimate)),by=true_value];fwrite(G,file.path(OT,'SuppFig1_corrected_rP_simulation_summary.tsv'),sep='\t')
p1<-ggplot(A,aes(cor_GE_selected,100*bias,color=analysis))+geom_hline(yintercept=0,linetype=2,color=grey)+geom_point(alpha=.35,size=1)+scale_color_manual(values=c('Binary disease + liability transformation'='#D89000','Continuous latent liability'=blue))+labs(x='Protein-residual correlation after baseline-case exclusion',y='PDV estimation bias (percentage points)',title='Selection induces dependence',color=NULL)+th+guides(color=guide_legend(ncol=1))
p2<-ggplot(B,aes(biv,tri))+geom_abline(slope=1,intercept=0,linetype=2,color=grey)+geom_point(alpha=.35,color=purple,size=1)+px()+pct()+labs(x='Bivariate REML PDV',y='Trivariate REML PDV',title='Agreement for the combined 0-10-year interval',subtitle='Original simulation transformation, as in Fig. 2a')+th
C<-read('SuppFig1c_analytical_SE_bar_summary.tsv')
stopifnot(nrow(C)==24L,all(C$low<=C$estimate),all(C$high>=C$estimate))
C[,method:=factor(estimator,levels=c('univariate_prevalent_excluded','modelD_bivariate','modelD_trivariate'),labels=c('Univariate','Bivariate','Trivariate'))]
C[,generating_PDV:=factor(true_value,levels=c(0,.05,.2,.5),labels=c('0%','5%','20%','50%'))]
C[,quantity:=factor(quantity,levels=c('Empirical s.d.','RMS analytical s.e.'))]
fwrite(C,file.path(OT,'SuppFig1c_analytical_SE_bar_summary.tsv'),sep='\t')
p3<-ggplot(C,aes(generating_PDV,100*estimate,fill=method,alpha=quantity,group=interaction(method,quantity,lex.order=TRUE)))+geom_col(position=position_dodge(.84),width=.78,color='grey35',linewidth=.25)+geom_errorbar(aes(ymin=100*low,ymax=100*high),position=position_dodge(.84),width=.12,linewidth=.35,alpha=1)+scale_fill_manual(values=c('#D89000',blue,'#2E8B57'),name=NULL)+scale_alpha_manual(values=c('Empirical s.d.'=.4,'RMS analytical s.e.'=1),name=NULL)+scale_y_continuous(expand=expansion(mult=c(0,.08)))+labs(x='Generating PDV',y='PDV uncertainty (percentage points)',title='Analytical REML s.e. calibration',subtitle='Equal weighting of settings; 95% Monte Carlo intervals')+th+theme(legend.box='vertical',legend.spacing.y=unit(0,'pt'),legend.key.height=unit(11,'pt'),legend.text=element_text(size=8))+guides(fill=guide_legend(nrow=1,order=1,override.aes=list(alpha=1)),alpha=guide_legend(nrow=1,order=2,override.aes=list(fill='grey40')))

p4<-ggplot(G,aes(factor(true_value),estimate))+geom_col(fill=purple,width=.65)+geom_errorbar(aes(ymin=estimate-1.96*mcse,ymax=estimate+1.96*mcse),width=.15)+geom_point(aes(y=true_value),shape=95,size=9)+labs(x='Generating proteomic correlation',y='Mean corrected correlation',title='Final selection-corrected estimator',subtitle='Error bars: 95% Monte Carlo intervals for the mean')+th
save(list(p1,p2,p3,p4),'SuppFig1_simulation_diagnostics','Supplementary Figure 1 | Simulation diagnostics','Panels a-c retain the original simulation normalization. Panel d uses final corrected simulations.\nFinal corrected replicate-level standard errors are unavailable; panel d does not establish confidence-interval coverage.')
