#!/usr/bin/env Rscript
arguments <- commandArgs(FALSE)
this <- normalizePath(sub('^--file=','',grep('^--file=',arguments,value=TRUE)[1]))
here <- dirname(this)
root <- normalizePath(file.path(here,'..','..'))
.libPaths(c(file.path(here,'Rlib'),.libPaths()))
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(scales)
  library(patchwork)
})
cairo_pdf <- function(filename,...) grDevices::pdf(file=filename,...,useDingbats=FALSE)
helpers <- file.path(here,'helpers')
for (name in c('manuscript_helpers.R','main_figure_style.R','highlight_diseases.R')) {
  source(file.path(helpers,name))
}
HIGHLIGHT_DISEASE_FILE <- file.path(here,'highlight_diseases.tsv')
SRC_DIR <- file.path(here,'tables')
FIGURE_DIR <- Sys.getenv('FIG4_EXPANDED_OUTPUT',unset=file.path(here,'rendered'))
TABLE_DIR <- file.path(FIGURE_DIR,'tables')
dir.create(TABLE_DIR,recursive=TRUE,showWarnings=FALSE)
source(file.path(here,'plot_definitions_current.R'))
pB <- main_panel_tag(pC,'b')
source(file.path(here,'clinical_panel_expanded.R'))
pC <- main_panel_tag(pD,'c')
figure <- wrap_plots(pA,pB,pC,nrow=1,widths=c(1,1,1.15))
ggsave(file.path(FIGURE_DIR,'Fig4_expanded.pdf'),figure,
       width=16.5,height=4.5,device=cairo_pdf,bg='white')
ggsave(file.path(FIGURE_DIR,'Fig4_expanded.png'),figure,
       width=16.5,height=4.5,dpi=300,bg='white')
for (i in 1:3) {
  for (ext in c('pdf','png')) {
    file <- file.path(FIGURE_DIR,paste0('Fig4',letters[i],'_expanded.',ext))
    plot <- list(pA,pB,pC)[[i]]
    if (ext=='pdf') {
      ggsave(file,plot,width=5.5,height=4.5,device=cairo_pdf,bg='white')
    } else {
      ggsave(file,plot,width=5.5,height=4.5,dpi=300,bg='white')
    }
  }
}
summary <- fread(file.path(SRC_DIR,'partial_figure_summary.tsv'))
fwrite(summary,file.path(TABLE_DIR,'Fig4_partial_summary.tsv'),sep='\t')
writeLines(c(
  'Figure 4, expanded covariates, 8 November 2026.',
  'a, Interpolated P50 across all 125 diseases. The dashed line marks the incident-case-weighted mean.',
  'b, BLUP+FE prediction R2 against full-proteome PDV calibrated to the average of the five held-out fold estimates, following the original Figure 4 procedure. The primary full-sample PDV is retained separately in the source table.',
  'The recovery summary is a ratio of weighted mean prediction R2 to weighted mean held-out-calibrated PDV on the same 125 diseases and weights.',
  'Both panels use age squared and selected disease-specific medication classes in addition to the canonical covariates.',
  'Point estimates are shown. Updated prediction uncertainty is conditional on fitted models. Original-design uncertainty is not used.',
  'c, Total prediction accuracy for a baseline of age, centered age squared, sex, BMI, smoking, alcohol and disease-specific selected targeted-medication classes, with either published CZ proteins or the expanded-design BLUP+FE predictor. Effects are estimated only in outer-training folds. The hybrid contribution retains its native observed-scale coefficient; sparse scaling and signature choice are learned in training.',
  'The same updated covariate-aware liability multiplier is applied to all three models. As in the existing analysis, its application to total baseline-inclusive R2 is an approximation. Total R2 is distinct from recovery of protein-only PDV.',
  'Panel c displays values capped at 150%; source values and aggregate means remain unbounded.',
  'Colors, filled highlighted points, arrow labels and panel proportions follow the existing Figure 4 style.'
),file.path(FIGURE_DIR,'Fig4_expanded_legend.txt'))
# Updated provenance replaces the old renderer's fixed numerical descriptions.
file.copy(file.path(FIGURE_DIR,'Fig4_expanded_legend.txt'),
          file.path(TABLE_DIR,'Fig4b_legend.txt'),overwrite=TRUE)
metadata <- fread(file.path(TABLE_DIR,'Fig4b_heldout_calibration_summary.tsv'))
metadata[,R2_changed:=TRUE]
metadata[,note:='Expanded-covariate point estimates; clinical comparison has conditional participant-jackknife uncertainty in accompanying tables']
fwrite(metadata,file.path(TABLE_DIR,'Fig4b_heldout_calibration_summary.tsv'),sep='\t')
file.copy(file.path(FIGURE_DIR,'Fig4_expanded_legend.txt'),file.path(TABLE_DIR,'Fig4c_baseline_augmented_legend.txt'),overwrite=TRUE)
writeLines(capture.output(sessionInfo()),file.path(TABLE_DIR,'R_sessionInfo.txt'))
