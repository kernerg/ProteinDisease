# Reproduce the cumulative PPC comparison after excluding PPC1.
# Run from the checkout root with the results root and a figure output path.
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
})
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
axes <- file.path(args[1], "02_pdv/primary/proteomic_axes")
out <- args[2]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
proteome <- fread(file.path(axes, "replicate_variance_fractions.tsv"))
disease <- fread(file.path(axes, "weighted_replicate_means.tsv"))[
  liability_model == "all_fixed_effects"
]
# The two denominators remain the full proteomic variance and the full hybrid
# disease component. Sum the individual shares within each shared deletion
# before estimating uncertainty on the cumulative share.
cumulative <- function(data, quantity) {
  rbindlist(lapply(2:10, function(k) {
    selected <- data[metric %in% paste0("PPC", 2:k)]
    stopifnot(setequal(selected$replicate, 0:50),
              !anyDuplicated(selected[, .(metric, replicate)]),
              nrow(selected) == 51L * (k - 1L), all(is.finite(selected$fraction)))
    selected[, .(fraction = sum(fraction)), by = replicate][,
      `:=`(last_PPC = k, quantity = quantity)]
  }))
}
replicates <- rbind(cumulative(proteome, "Proteomic variance"),
                   cumulative(disease, "Disease-associated component"))
jackknife_se <- function(x) sqrt(49 / 50 * sum((x - mean(x))^2))
summary <- replicates[, .(fraction = fraction[replicate == 0L],
                          SE = jackknife_se(fraction[replicate > 0L])),
                      by = .(last_PPC, quantity)]
paired <- dcast(replicates, replicate + last_PPC ~ quantity, value.var = "fraction")
paired[, difference := `Proteomic variance` - `Disease-associated component`]
contrasts <- paired[, .(difference = difference[replicate == 0L],
                         SE = jackknife_se(difference[replicate > 0L])), by = last_PPC]
contrasts[, p := 2 * pnorm(-abs(difference / SE))]
fwrite(replicates, file.path(out, "SuppFig02_PPC_replicates.tsv"), sep = "\t")
fwrite(summary, file.path(out, "SuppFig02_PPC_summary.tsv"), sep = "\t")
fwrite(contrasts, file.path(out, "SuppFig02_PPC_paired_contrasts.tsv"), sep = "\t")
# Show one jackknife SE on each cumulative fraction.
p <- ggplot(summary, aes(last_PPC, fraction, color = quantity, shape = quantity)) +
  geom_line(linewidth = .7) + geom_point(size = 2.5) +
  geom_errorbar(aes(ymin = fraction - SE, ymax = fraction + SE), width = .15) +
  scale_x_continuous(breaks = 2:10, labels = paste0("2–", 2:10)) +
  scale_y_continuous(labels = label_percent(accuracy = 1)) +
  scale_color_manual(values = c("Proteomic variance" = "#7C878E",
                              "Disease-associated component" = "#70449B")) +
  labs(x = "Included PPCs (PPC1 excluded)", y = "Cumulative fraction of original full total",
       color = NULL, shape = NULL) +
  theme_bw(base_size = 14) +
  theme(panel.grid.minor = element_blank(), legend.position = "top")
ggsave(file.path(out, "SuppFig02_PPC_cumulative.pdf"), p, width = 8, height = 5.3)
ggsave(file.path(out, "SuppFig02_PPC_cumulative.png"), p, width = 8, height = 5.3, dpi = 300)
