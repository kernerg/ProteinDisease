#!/usr/bin/env Rscript
# Render Supplementary Figure 11 from the per-disease PRS comparison table.
library(data.table)
library(ggplot2)
args <- commandArgs(TRUE)
if (length(args) != 2L) stop("Supply disease_results.tsv and an output directory.")
source("figures/supplementary/supp11_plot.R")
dir.create(args[2], recursive = TRUE, showWarnings = FALSE)
figure <- plot_prs_proteomic_comparison(fread(args[1]))
ggsave(file.path(args[2], "SuppFig11_PRS_and_proteomic_scores.pdf"), figure, width = 8, height = 3.5)
ggsave(file.path(args[2], "SuppFig11_PRS_and_proteomic_scores.png"), figure, width = 8, height = 3.5, dpi = 300)
