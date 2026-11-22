# Convert a total held-out prediction R² to the marginal interval liability
# scale. Use cohort frequencies as population proxies and retain prevalent
# cases in the evaluation cohort, as in the original incident contrast.
marginal_interval_prediction_multiplier <- function(n_prevalent, n_incident, n_participants) {
  baseline_frequency <- n_prevalent / n_participants
  incidence <- n_incident / n_participants
  end_frequency <- baseline_frequency + incidence

  # An incident case is above the end threshold and below the baseline
  # threshold. A liability shift changes that probability at both boundaries.
  derivative <- dnorm(qnorm(1 - end_frequency)) -
    dnorm(qnorm(1 - baseline_frequency))
  stopifnot(all(n_participants > 0), all(baseline_frequency >= 0),
            all(end_frequency < 1), all(incidence > 0),
            all(is.finite(derivative) & derivative > 0))
  incidence * (1 - incidence) / derivative^2
}
