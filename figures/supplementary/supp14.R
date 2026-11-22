#!/usr/bin/env Rscript
# Compare the same 0–10-year estimand from the two expanded-design fits.
# Supply the unrounded full-sample estimates as fractions, with one row per ICD code.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Supply matched_pdv.tsv and the output PDF path.")
suppressPackageStartupMessages(library(ggplot2))
d <- read.delim(args[[1]], stringsAsFactors = FALSE)
required <- c("code", "pdv_bivariate", "pdv_trivariate")
stopifnot(all(required %in% names(d)), nrow(d) > 1L, !anyNA(d$code),
          !anyDuplicated(d$code), all(is.finite(d$pdv_bivariate)),
          all(is.finite(d$pdv_trivariate)))
p <- ggplot(d, aes(pdv_bivariate, pdv_trivariate)) +
  geom_abline(linetype = 2, colour = "grey65") +
  geom_point(colour = "#673E97", alpha = 0.75) +
  coord_equal() +
  scale_x_continuous(labels = scales::label_percent()) +
  scale_y_continuous(labels = scales::label_percent()) +
  labs(x = "0–10-year PDV, bivariate REML", y = "0–10-year PDV, trivariate REML") +
  theme_classic()
ggsave(args[[2]], p, width = 5, height = 5)
