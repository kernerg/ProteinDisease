# Liability scales used for prediction

The denominator depends on what is evaluated; the scales are not interchangeable.

| Analysis | Evaluation | Reported scale |
| --- | --- | --- |
| Figure 4c: clinical alone, clinical + CZ, clinical + BLUP+FE | Raw held-out score versus incident status | Total liability |
| Clinical + PRS, with or without protein scores | Raw held-out score versus incident status | Total liability |
| Clinical-inclusive training-size and clinical-baseline sensitivity analyses | Raw held-out score versus incident status | Total liability |
| Protein-only and covariate-adjusted PRS + protein prediction; temporal and cross-ancestry protein prediction | Covariate-adjusted score versus covariate-adjusted phenotype | Residual liability |
| PDV, including Figure 4b's fold-wise PDV denominator | Protein-associated variance conditional on fixed covariates | Residual liability |

Clinical-inclusive predictions use the shared marginal interval conversion in
`shared/marginal_interval_prediction.R`. It uses baseline and end-of-interval
marginal disease frequencies and the incident-case fraction. It does not apply
the fixed-effect-aware residual conversion to a score containing those effects.
All models in a paired clinical comparison use the same disease-specific factor.
Whether protein inputs were residualized during training does not change this
rule: the evaluated combined score includes the clinical prediction.

Figure 4b uses residual liability on both axes. Figure 4c uses total liability
on both axes.
