# Across-disease averaging convention

The default aggregate fraction, recovery, retention or relative change is a ratio of weighted averages: sum(w*numerator)/sum(w*denominator). Numerator and denominator must use the identical disease set and weights. Common 0-10-year incident-case weights are used unless the analysis explicitly defines another weighting (e.g. temporal heterogeneity weights also include the absolute PDV change).

Recompute that ratio within every shared participant bootstrap or jackknife deletion, using the analysis's prescribed resampled weights. Never combine a ratio-of-averages point estimate with uncertainty for an average of disease-specific ratios. Preserve unbounded estimates for computation; clipping is visual only. Do not silently remove small/negative denominators to obtain a preferred result; report undefined aggregate ratios.

Disease-specific ratios remain necessary for per-disease plots/tests. A weighted average of those ratios is a sensitivity analysis and must be explicitly labeled as such in text, tables and figure legends. When averaging interval-specific recovery summaries, form the across-disease ratio separately in each interval, then average the intervals with the stated weights.

Ordinary weighted mean PDV, prediction R2, P50 and correlation summaries remain means of those disease-level estimands. They must not be redefined as pooled variance or covariance ratios. In particular, a mean correlation is not replaced by a pooled covariance divided by pooled standard deviations. Baseline-inclusive total R2 is not divided by protein-only PDV without a justified common estimand.

For Fig4b prediction recovery use the explicitly identified held-out-fold PDV denominator; full-sample PDV recovery is a separately labeled comparison. Apply ratio-of-averages within each denominator choice; do not mix them.

Suggested Methods sentence: Across diseases, aggregate recovery and other relative summaries were calculated as ratios of incident-case-weighted means, using the same diseases and weights for the numerator and denominator; uncertainty was obtained by recomputing these ratios within each resample. Averages of disease-specific ratios were retained only as labeled sensitivity analyses.
