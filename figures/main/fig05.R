#!/usr/bin/env Rscript
# Plot matched protein and SNP estimates and the 18 modality components.
# Run from the checkout root. Both paths are supplied by the analyst.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript figures/main/fig05.R <figure-input-directory> <output-directory>")
input_dir <- args[[1]]
output_dir <- args[[2]]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
source("figures/main/style.R", local = TRUE)
a <- point(read('fullcohort_panel_a_inputs.tsv'))
stopifnot(nrow(a)==125L,all(a$N==31082L))
a[,`:=`(x=pmax(0,pmin(1,protein)),y=pmax(0,pmin(1,snp)))]
p5a <- ggplot(a,aes(x,y))+
  geom_vline(xintercept=weighted.mean(a$protein,a$n_incident),linetype=2,color=purple,linewidth=.45)+
  geom_hline(yintercept=weighted.mean(a$snp,a$n_incident),linetype=2,color='#2E8B57',linewidth=.45)+dot(a)+
  scale_x_continuous(labels=axis_pct,breaks=seq(0,1,.25))+
  scale_y_continuous(labels=axis_pct,breaks=seq(0,1,.25))+
  labs(x='Protein-associated liability (PDV)',y=expression('Common-SNP-associated liability ('*h^2*')'),tag='a')+base
p5a <- labels_layer(p5a,a,pos(c('B37','I10','J96','N18','E11','E03'),
 c(.29,.40,.44,.61,.87,.98),c(.49,.36,.09,.275,.36,.21),c(0,1,0,0,1,1),
 c(FALSE,TRUE,TRUE,FALSE,FALSE,FALSE)))
z <- read('points.tsv')
stopifnot(nrow(z)==2250L,all(z$N==14833L))
T <- z[,.(mean_liability=weighted.mean(H,n_incident),n_diseases=.N),by=.(model,component)]
stopifnot(nrow(T)==18L,all(T$n_diseases==125L))
jk_path <- file.path(input_dir, 'summary_with_jackknife_se.tsv')
if (file.exists(jk_path)) {
  jk <- fread(jk_path)
  stopifnot(nrow(jk)==18L,!anyDuplicated(jk[,.(model,component)]),
            all(is.finite(jk$jackknife_se)),all(jk$jackknife_se>=0))
  T <- merge(T,jk[,.(model,component,jackknife_se,checked_mean=mean_liability)],
             by=c('model','component'),all.x=TRUE)
  stopifnot(!anyNA(T$jackknife_se),max(abs(T$mean_liability-T$checked_mean))<1e-10)
}
modalities <- c('protein','snp','icd','metabolomics','treatment')
bar_order <- c('Single','+G','+D','+M','+T','+P','Full')
colors <- c(protein=purple,snp='#2E8B57',icd='#C54D50',metabolomics='#DB9900',treatment='#3576AC')
source('figures/main/fig05_bars.R',local=TRUE)
save(5,p5a+pB+plot_layout(widths=c(1,2.8)),17)
