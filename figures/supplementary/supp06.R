#!/usr/bin/env Rscript
# Render Supplementary Figure 6 from saved disease-level or simulation summaries.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Supply the figure input and output directories.")
input_dir <- args[[1]]
out <- args[[2]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
source("figures/supplementary/style.R", local = TRUE)
d <- fread(file.path(input_dir,'random_panel_point_estimates.tsv'))[liability_model=='all_fixed_effects'&replicate==0]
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
