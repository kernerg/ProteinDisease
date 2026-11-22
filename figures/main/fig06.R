#!/usr/bin/env Rscript
# Plot interval-specific PDV and selection-corrected proteomic correlations.
# Run from the checkout root. Both paths are supplied by the analyst.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript figures/main/fig06.R <figure-input-directory> <output-directory>")
input_dir <- args[[1]]
output_dir <- args[[2]]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
source("figures/main/style.R", local = TRUE)
colors <- c(pal,Other=purple,weighted_average='#18202B')
a <- point(read('Fig6a_expanded_point_estimates.tsv'))
b <- point(read('Fig6b_expanded_point_estimates.tsv'))
stopifnot(nrow(a)==125L,nrow(b)>0L)
b[, `:=`(x=rP_display,y=rank)]
p6a <- ggplot(a,aes(x,y))+geom_abline(linetype=2,color='grey65')+dot(a)+
  scale_x_continuous(labels=axis_pct,breaks=seq(0,1,.25))+
  scale_y_continuous(labels=axis_pct,breaks=seq(0,1,.25))+
  coord_equal(xlim=c(0,1.03),ylim=c(0,1.03))+
  labs(x='PDV, 0-5 years',y='PDV, 5-10 years',tag='a')+base
p6a <- labels_layer(p6a,a,pos(c('B37','I10','J96','N18','E03','E11'),
 c(.18,.40,.61,.52,.98,.98),c(.39,.36,.39,.75,.89,.73),c(1,1,0,1,1,1),
 c(TRUE,TRUE,FALSE,FALSE,FALSE,FALSE)))
p6b <- ggplot(b,aes(x,y))+geom_segment(aes(xend=1,yend=y),linewidth=.3,color='grey85')+
  geom_vline(xintercept=1,linetype=2,color='grey65')+dot(b)+
  scale_y_continuous(breaks=NULL)+scale_x_continuous(breaks=breaks_pretty(n=5))+
  labs(x=expression('Bias-corrected cross-interval correlation, '*r[P]),y='Diseases ranked by correlation',tag='b')+base
p6b <- labels_layer(p6b,b,pos(c('N18','I10','B37'),c(.91,.985,.99),c(22,57,80),1))

save(6,p6a+p6b+plot_layout(widths=c(1,1)),11.4)
