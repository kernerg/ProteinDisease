# Across-disease averaging convention

The default aggregate fraction, recovery, retention or relative change is a ratio of weighted averages: sum(w*numerator)/sum(w*denominator). Numerator and denominator must use the identical disease set and weights. Common 0-10-year incident-case weights are used unless the analysis explicitly defines another weighting (e.g. temporal heterogeneity weights also include the absolute PDV change).

Recompute that ratio within every shared participant bootstrap or jackknife deletion, using the analysis's prescribed resampled weights.

Disease-specific ratios remain necessary for per-disease plots/tests.

Ordinary weighted mean PDV, prediction R2, P50 and correlation summaries remain means of those disease-level estimands.

For Fig4b prediction recovery use the explicitly identified held-out-fold PDV denominator.
