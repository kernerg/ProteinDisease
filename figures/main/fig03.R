#!/usr/bin/env Rscript
# Panel a shows full-sample PDV. Panel b compares the leading PPCs.
# Run from the checkout root. Both paths are supplied by the analyst.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript figures/main/fig03.R <figure-input-directory> <output-directory>")
input_dir <- args[[1]]
output_dir <- args[[2]]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
source("figures/main/style.R", local = TRUE)
a <- point(read('fig3a.tsv'))
# Clip displayed points only; rankings, tests and means use raw estimates.
raw_mean <- weighted.mean(a$PDV_0to10, a$n_incident_0to10)
a[, `:=`(x=disease_rank,y=pmin(1,pmax(0,PDV_0to10)),significance=ifelse(q_PDV_detection<.05,'FDR < 0.05','FDR >= 0.05'))]
stopifnot(nrow(a)==125L,all(is.finite(a$PDV_0to10)))
fwrite(a[,.(code,raw_PDV=PDV_0to10,display_PDV=y)],file.path(output_dir,'Fig3a_display_values.tsv'),sep='\t')
p3 <- ggplot(a,aes(x,y))+geom_hline(yintercept=raw_mean,linetype=2,color=purple)+
  geom_point(data=a[color_key=='Other'],aes(fill=significance),shape=21,color=purple,size=2.5,stroke=.55)+
  geom_point(data=a[color_key!='Other'],aes(color=color_key),shape=16,size=3)+
  scale_fill_manual(values=c('FDR < 0.05'=purple,'FDR >= 0.05'='white'),name=NULL)+
  scale_x_continuous(breaks=NULL,limits=c(0,129))+scale_y_continuous(labels=axis_pct,breaks=seq(0,1,.25),limits=c(0,1.06))+
  labs(x='Diseases ranked by PDV',y='PDV (0-10 years)',tag='a')+base
p3 <- labels_layer(p3,a,pos(c('B37','I10','J96','N18','E11','E03'),
  c(87,106,106,114,122,123),c(.277,.409,.474,.61,.90,1.025),1))

# Compare each frozen natural axis with its share of the fitted hybrid
# disease component. Both series display one participant-jackknife SE.
ppc <- read("fig3b.tsv")
stopifnot(nrow(ppc) == 20L, all(is.finite(ppc$SE_fraction)))
ppc[, quantity := factor(quantity, levels = c("Proteomic variance", "Disease-associated component"))]
dodge <- position_dodge(width = .8)
p3b <- ggplot(ppc, aes(factor(PPC_number), fraction, fill = quantity)) +
  geom_col(position = dodge, width = .72) +
  geom_errorbar(aes(ymin = fraction - SE_fraction, ymax = fraction + SE_fraction),
                position = dodge, width = .18, linewidth = .35) +
  scale_fill_manual(values = c("grey72", purple), name = NULL) +
  scale_y_continuous(labels = axis_pct) +
  labs(x = "Proteomic principal component", y = "Fraction", tag = "b") + base
save(3, p3 + p3b + plot_layout(widths = c(1.03, 1)), 11.7, 4.8)
