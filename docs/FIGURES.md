# Figure guide

Figures are drawn from collected results, separately from model fitting.
Use the section plot.R scripts for main figures. The index below identifies
the renderers or collectors for supplementary outputs.

| Output | Script or producer |
| --- | --- |
| Figure 1 | `figures/main/Fig1.svg` |
| Figure 2 | `figures/main/fig02.R` |
| Figure 3 | `figures/main/fig03.R` |
| Figure 4 | `figures/main/fig04.R` |
| Figure 5 | `figures/main/fig05.R` |
| Figure 6 | `figures/main/fig06.R` |
| Supplementary Figure 1 | `See docs/FIGURES.md` |
| Supplementary Figure 3 | `See docs/FIGURES.md` |
| Supplementary Figure 4 | `figures/supplementary/supp04.R` |
| Supplementary Figure 5 | `See docs/FIGURES.md` |
| Supplementary Figure 6 | `figures/supplementary/supp06.R` |
| Supplementary Figure 7 | `figures/supplementary/supp07.R` |
| Supplementary Figure 8 | `See docs/FIGURES.md` |
| Supplementary Figure 10 | `See docs/FIGURES.md` |
| Supplementary Figure 12 | `See docs/FIGURES.md` |
| Supplementary Figure 15 | `See docs/FIGURES.md` |
| Supplementary Figure 17 | `See docs/FIGURES.md` |
| Supplementary Figure 2 | `figures/supplementary/supp02.R` |
| Supplementary Figure 9 | `03_localization/secondary/alternative_ranking/collect.R` |
| Supplementary Figure 11 | `figures/supplementary/supp11.R` |
| Supplementary Figure 13 | `figures/supplementary/prediction_sensitivities.R` |
| Supplementary Figure 14 | `figures/supplementary/prediction_sensitivities.R` |
| Supplementary Figure 16 | `06_temporal/secondary/estimator_agreement/collect.R` |

The detailed input paths are in `figures/figure_index.tsv`. Results paths are
relative to the analyst's chosen Results directory. Missing inputs remain
explicit; the rendering tool never runs models or replaces missing estimates.

```sh
python3 tools/render_figures.py "$PD_RUN_ROOT" --render-available \
  --only "Figure 3" "Supplementary Figure 2"
```

Prior-design supporting analyses include frozen PPC biology, random-panel and
individual-drug sensitivities, and the retained empirical moment validation.
Keep those design labels in figure captions. The medication-free archived
prediction sensitivity also omits age squared.

For current limitations, see [reproduction notes](REPRODUCIBILITY.md).
