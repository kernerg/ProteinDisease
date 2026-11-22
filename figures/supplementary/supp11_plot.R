# Compare the two proteomic scores within each clinical design.
# The collector supplies a marginal calibration in the clinical panel
# and conditional calibration in the PRS + PrRS panel.
plot_prs_proteomic_comparison <- function(results) {
  comparison <- rbindlist(lapply(c(FALSE, TRUE), function(clinical) {
    prefix <- if (clinical) "Clinical_PRS_" else "PRS_"
    data <- copy(results[method %in% paste0(prefix, c("Sparse", "Hybrid"))])
    data[, predictor := ifelse(grepl("Hybrid$", method), "BLUP+FE", "CZ")]
    data[, panel := if (clinical) "Clinical + PRS + PrRS\nTotal liability" else "PRS + PrRS\nResidual liability"]
    data
  }))
  stopifnot(nrow(comparison) == 20L,
            !anyDuplicated(comparison[, .(code, panel, predictor)]),
            all(is.finite(comparison$R2_liability)))
  points <- dcast(comparison, code + panel ~ predictor, value.var = "R2_liability")
  ggplot(points, aes(CZ * 100, `BLUP+FE` * 100)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey60") +
    geom_point(color = "#604090", size = 2.5) +
    geom_text(aes(label = code), nudge_y = 2, size = 3) +
    facet_wrap(~panel, scales = "free") +
    scale_y_continuous(expand = expansion(add = c(1, 3))) +
    labs(x = "CZ prediction R² (%)", y = "BLUP+FE prediction R² (%)") +
    theme_classic(base_size = 11)
}
