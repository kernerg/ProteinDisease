suppressPackageStartupMessages({library(data.table); library(ggplot2);library(scales)})
out <- 'output/supp_figures_current_nov12'
prev <- 'output/citation_handoff_nov05/o2_figures'
save_grid <- function(file,plots,nrow=1,width=10,height=4.2) {
  pdf(file.path(out,file),width,height,useDingbats=FALSE)
  grid::grid.newpage()
  cols <- ceiling(length(plots)/nrow)
  grid::pushViewport(grid::viewport(layout=grid::grid.layout(nrow,cols)))
  for (i in seq_along(plots)) print(plots[[i]],vp=grid::viewport(layout.pos.row=(i-1)%/%cols+1,layout.pos.col=(i-1)%%cols+1))
  grid::popViewport()
  invisible(dev.off())
}
placeholder <- function(id,title,reason) {
  pdf(file.path(out,sprintf('SuppFig%02d_PLACEHOLDER.pdf',id)),width=9,height=4.5)
  grid::grid.rect(width=.92,height=.78,gp=grid::gpar(fill='#F5F4F7',col='#D5CEDD'))
  grid::grid.text(sprintf('SUPPLEMENTARY FIGURE %d  |  PLACEHOLDER',id),y=.70,gp=grid::gpar(col='#604087',fontsize=12,fontface=2))
  grid::grid.text(paste(strwrap(title,60),collapse='\n'),y=.54,gp=grid::gpar(fontsize=17,fontface=2))
  grid::grid.text(paste(strwrap(reason,88),collapse='\n'),y=.35,gp=grid::gpar(col='#444444',fontsize=11))
  invisible(dev.off())
}
theme <- theme_classic(base_size=11)+theme(plot.title=element_text(size=11,face='bold'),legend.position='top',legend.text=element_text(size=9))
purple <- '#604087'
pct <- scale_y_continuous(labels=label_percent())
placeholder(2,'Cumulative proteomic-axis contributions to PDV',
            'Replace with the expanded-covariate PPC analysis, including the comparison with and without PPC1. Previous-design results are available separately.')
placeholder(9,'Sensitivity of localization to the protein ranking method',
            'Replace with the expanded-covariate comparison of BLUP and alternative rankings. The previous-design figure should be cited only if the text explicitly describes that design.')
placeholder(14,'Empirical full-interval PDV from bivariate and trivariate REML',
            'Replace with the matched expanded-covariate comparison of 0-10-year PDV. Supplementary Figure 1b is a simulation, while this citation describes real data.')
d <- fread('output/PDV_reproduction_handoff/secondary/random_panel_size/random_panels/random_panel_point_estimates.tsv')[liability_model=='all_fixed_effects'&replicate==0]
stopifnot(nrow(d)==1875L,all(d[,uniqueN(code),by=panel_id]$V1==125L))
matched <- d[,.(valid=all(fit_ok & is.finite(estimate))),by=code][valid==TRUE,code]
stopifnot(length(matched)==124L)
d <- d[code %in% matched]
s <- d[,.(PDV=weighted.mean(estimate,n_incident)),by=.(protein_count,panel_id)]
m <- s[,.(PDV=mean(PDV)),by=protein_count]
fwrite(s,file.path(out,'SuppFig06_source.tsv'),sep='\t')
plot6 <- ggplot(m,aes(factor(protein_count),PDV)) + geom_col(fill=purple,width=.58) +
  geom_point(data=s,position=position_jitter(width=.08,height=0,seed=15),color='#F1E8F6',size=2) +
  pct+labs(x='Number of randomly selected proteins',y='Incident-case-weighted mean PDV',
           subtitle='Previous covariates; 124 matched diseases. Dots show the five panels per size.')+theme
save_grid('SuppFig06_protein_panel_size.pdf',list(plot6),width=6.7)
L <- fread('output/p50_expanded_uncertainty_nov09/disease_summary.tsv')
stopifnot(nrow(L)==125L,all(L$P50>0),all(L$P50_bootstrap_low>0))
L[,rank:=frank(P50)]
ct <- cor.test(L$PDV,L$P50)
sim <- fread(file.path(prev,'tables/SuppFig5_simulation_validation.tsv'))
arch <- fread(file.path(prev,'tables/SuppFig5c_simulated_architecture.tsv'))
pp <- list(
ggplot(L,aes(PDV,P50))+geom_point(color=purple,alpha=.7)+scale_x_continuous(labels=label_percent())+
  scale_y_log10()+labs(x='Full-sample PDV',y='P50 (proteins)',title='a  Localization and disease-component magnitude',
                      subtitle=sprintf('125 diseases; Pearson r = %.3f, p = %.2g',ct$estimate,ct$p.value))+theme,
ggplot(sim,aes(setting,fraction,color=method))+geom_point(position=position_dodge(.45),size=2)+
  geom_errorbar(aes(ymin=center-half,ymax=center+half),position=position_dodge(.45),width=.18)+coord_flip()+pct+
  labs(x=NULL,y='Fraction at or above greedy-oracle P50',color=NULL,title='b  Localization simulation validation')+theme,
ggplot(arch,aes(factor(n_causal),count,color=quantity,shape=quantity,group=quantity))+geom_line()+geom_point(size=2)+
  facet_wrap(~generating_PDV)+scale_y_log10()+labs(x='Generating causal proteins',y='Protein count',color=NULL,shape=NULL,
  title='c  Estimated and oracle localization in simulations')+theme,
ggplot(L,aes(rank,P50))+geom_linerange(aes(ymin=P50_bootstrap_low,ymax=P50_bootstrap_high),alpha=.4)+
  geom_point(color=purple,size=1.2)+scale_y_log10()+labs(x='Diseases ordered by P50',y='P50 (proteins)',
  title='d  Disease-level localization uncertainty',subtitle='Conditional shared-fold bootstrap 95% intervals')+theme)
save_grid('SuppFig07_localization_validation.pdf',pp,nrow=2,width=12,height=8)
s <- fread('output/prediction_uncertainty_nov10/disease_summary.tsv')
z <- dcast(s,code~method,value.var='estimate')
q <- fread('output/prediction_uncertainty_nov10/paired_BLUP_tests.tsv')
D <- merge(z,q,by='code')
stopifnot(nrow(D)==125L,max(abs(D$HYBRID-D$BLUP-D$difference))<1e-10)
D[,rank:=frank(difference,ties.method='first')]
D[,FDR_group:=ifelse(FDR<.05,'FDR < 5%','FDR >= 5%')]
fwrite(D,file.path(out,'SuppFig10_source.tsv'),sep='\t')
p1 <- ggplot(D,aes(BLUP,HYBRID))+geom_abline(linetype=2,color='grey60')+
  geom_point(color=purple,alpha=.7)+scale_x_continuous(labels=label_percent())+pct+
  labs(x='Conventional BLUP prediction R-squared',y='BLUP+FE prediction R-squared',title='a  Protein-only prediction across 125 diseases')+theme
p2 <- ggplot(D,aes(rank,difference))+geom_hline(yintercept=0,linetype=2,color='grey60')+
  geom_linerange(aes(ymin=difference-1.96*SE,ymax=difference+1.96*SE),alpha=.3)+
  geom_point(aes(color=FDR_group),size=1.4)+scale_color_manual(values=c(purple,'grey50'))+pct+
  labs(x='Diseases ordered by paired difference',y='BLUP+FE minus BLUP R-squared',color=NULL,
       title='b  Paired differences',subtitle='Conditional participant-jackknife 95% intervals')+theme
save_grid('SuppFig10_BLUP_FE_vs_BLUP.pdf',list(p1,p2),width=11,height=4.6)
cat('PASS: regenerated three figures from saved data and created three placeholders\n')
