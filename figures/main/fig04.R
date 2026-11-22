#!/usr/bin/env Rscript
# Plot held-out localization, fold-wise recovery, and clinical prediction.
# Run from the checkout root. Both paths are supplied by the analyst.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript figures/main/fig04.R <figure-input-directory> <output-directory>")
input_dir <- args[[1]]
output_dir <- args[[2]]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
source("figures/main/style.R", local = TRUE)
a <- point(read('fig4a.tsv'))
a[,`:=`(x=disease_rank,y=P50_final)]
b <- point(read('fig4b.tsv'))
# Keep raw regression and estimates; clip only displayed coordinates.
raw_regression <- lm(R2 ~ PDV_heldout_0to10,data=b)
b[,`:=`(x=pmin(1,pmax(0,PDV_heldout_0to10)),y=pmin(1,pmax(0,R2)))]
fwrite(b[,.(code,raw_PDV=PDV_heldout_0to10,display_PDV=x,raw_R2=R2,display_R2=y)],
 file.path(output_dir,'Fig4b_display_values.tsv'),sep='\t')
stopifnot(nrow(a)==125L,nrow(b)==125L)
p4a <- ggplot(a,aes(x,y))+geom_hline(yintercept=weighted.mean(a$y,a$n_incident),linetype=2,color=purple)+dot(a)+
  scale_y_log10(breaks=c(5,10,20,50,100,200,500,1000,2000),labels=label_number())+
  scale_x_continuous(breaks=NULL,limits=c(0,131))+
  labs(x='Diseases ranked by localization',y=expression(P[50]*' (proteins)'),tag='a')+base
p4a <- labels_layer(p4a,a,pos(c('E03','B37','I10','N18','E11','J96'),
 c(5,10,46,64,76,120),c(3.6,10,125,253,180,870),c(0,0,1,1,0,1)))
lim <- 1.04
p4b <- ggplot(b,aes(x,y))+geom_abline(linetype=2,color='grey70',linewidth=.45)+
  geom_abline(intercept=coef(raw_regression)[1],slope=coef(raw_regression)[2],color='grey35',linewidth=.55)+dot(b)+
  scale_x_continuous(labels=axis_pct,breaks=seq(0,1,.25),limits=c(0,lim))+scale_y_continuous(labels=axis_pct,breaks=seq(0,1,.25),limits=c(0,lim))+
  labs(x='PDV averaged across held-out folds\n(residual liability scale)',y=expression('Residual-liability BLUP+FE prediction '*R^2),tag='b')+base
p4b <- labels_layer(p4b,b,pos(c('B37','I10','J96','N18','E03','E11'),
 c(.04,.48,.50,.71,.92,.98),c(.15,.26,.057,.50,.70,.64),c(0,1,0,1,1,1),
 c(TRUE,TRUE,FALSE,FALSE,FALSE,FALSE)))
c <- read('fig4c.tsv')
stopifnot(nrow(c)==26L,!anyDuplicated(c$code))
# Use the actual estimates up to 150%. Keep a common range on both axes
# so the diagonal still represents equal baseline and augmented accuracy.
panel_limit <- max(1.06, min(1.5, max(c$baseline,c$baseline_sparse,c$baseline_HYBRID)) + .06)
c <- rbindlist(list(c,c[,.(code='weighted_average',baseline=weighted.mean(baseline,n_incident),
  baseline_sparse=weighted.mean(baseline_sparse,n_incident),baseline_HYBRID=weighted.mean(baseline_HYBRID,n_incident))]),fill=TRUE)
c <- point(c)
c[,`:=`(x=pmin(1.5,pmax(0,baseline)),cz=pmin(1.5,pmax(0,baseline_sparse)),y=pmin(1.5,pmax(0,baseline_HYBRID)))]
long <- rbindlist(list(c[,.(code,x,y=cz,color_key,method='Clinical + CZ')],c[,.(code,x,y,color_key,method='Clinical + BLUP+FE')]))
long[,method:=factor(method,levels=c('Clinical + CZ','Clinical + BLUP+FE'))]
p4c <- ggplot(c,aes(x,y))+geom_abline(linetype=2,color='grey70',linewidth=.45)+
  geom_segment(aes(xend=x,y=cz,yend=y,color=color_key),linewidth=.5,alpha=.5)+
  geom_point(data=long[color_key=='Other'],aes(x,y,shape=method),color=purple,size=2.3,alpha=.75)+
  geom_point(data=long[color_key!='Other'],aes(x,y,shape=method,color=color_key),size=3)+
  scale_shape_manual(values=c('Clinical + CZ'=17,'Clinical + BLUP+FE'=16),name=NULL)+
  scale_x_continuous(labels=axis_pct,limits=c(0,panel_limit))+
  scale_y_continuous(labels=axis_pct,limits=c(0,panel_limit))+
  labs(x=expression('Total-liability clinical/treatment baseline '*R^2),y=expression('Total-liability baseline + protein '*R^2),tag='c')+base+
  guides(shape=guide_legend(override.aes=list(color='grey25',size=3)))
p4c <- labels_layer(p4c,c,pos(c('E03','N18','E11','I10','J96','weighted_average'),
 c(.16,.25,.61,.50,.11,.26),c(.69,.54,1.01,.60,.15,.41),c(0,0,0,0,0,0),
 c(FALSE,FALSE,FALSE,FALSE,FALSE,FALSE)))
save(4,p4a+p4b+p4c+plot_layout(widths=c(1,1,1.12)),16.5)
