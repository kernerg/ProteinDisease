# Verification record

The package contains the production routes for the reported main and secondary
analyses, their collectors and the six main figures, fourteen supplementary
figures and four tables. It starts from the **prepared, authorized SourceData**
described in `INPUT_CONTRACT.md`; upstream UK Biobank release processing is
outside that boundary.

## Completed checks

| Check | Evidence |
| --- | --- |
| Source alignment | All 125 diseases passed participant/fold, covariate-design, protein-source and primary/temporal case-count checks. |
| Published CZ scores | All 31 scores reconstructed from raw SourceData; maximum absolute difference 3.56 × 10⁻¹⁵. |
| Current cross-modality geometry | Rebuilt from SourceData; all 18 E11 model components reproduced within 8.64 × 10⁻⁸. |
| Prediction collectors | Ten disease/weighted/paired result tables matched retained submission references within 10⁻¹⁰. |
| Cohort workbook | All 12 worksheets rebuilt from SourceData; 72,738 cells checked, maximum numerical difference 2.98 × 10⁻⁹. |
| Gaussian moment controls | Seven first replicates reproduced exactly; both simulation-summary hashes matched the original adaptive-weight campaign. |
| Covariate and panel examples | Three covariate-design and four retained-design REML quantities reproduced within 10⁻⁴; a random-panel example differed by at most 3.66 × 10⁻⁷. |
| Temporal diagnostics | All 114 diseases and 51 shared deletions passed diagonal-prediction, weighted-mean, paired-SE and decomposition checks. |
| BPR preparation | All 2,418 archived weights reconstructed exactly; the 125-disease collector passed. |
| Release structure | All 24 final artifacts have a producer; all 120 submission numerical worksheets have source mappings. |

Syntax checks cover all R, Python and shell scripts. The plain-workbook writer
also checks literal strings, identifiers, numeric precision and blank cells.
The final export receipt records workbook checksums and worksheet counts.

## Scope of these checks

This verification uses existing validated fits plus selected SourceData-to-fit
replays. It does **not** claim that every scientific model was refitted in a
new clean run. The original Figure 2 data and plotting specification are
preserved. Historical per-replicate localization simulation files were absent
from their old archive; the original aggregate results are preserved and the
seeded 600-replicate generator/collector is included, without claiming that
campaign was rerun during release assembly.

Frozen external references—including clinical/formulation review, published
score weights, protein annotations and pQTL summaries—are explicit inputs.
They are not silently fetched from changing online services. Generated disease
fits and summaries belong under results, not SourceData.

## Reporting details retained

- Clinical-inclusive prediction uses total liability; PDV and adjusted
  protein-only prediction use residual liability.
- Recovery/retention use ratios of matched weighted means within shared resamples.
- The archived medication-free sensitivity also omits age squared.
- Six failed 25%-training tasks remain excluded; the reported curve uses
  50%, 75% and 100% training sizes.
- One N17 localization fold at K=5 failed; omitting that grid point did not
  change its P50. Failed fits are not relabeled as successful.
- Supplementary Table 3 does not report a paired full/fold PDV difference test.
  Its separate SEs must not be combined as if independent.
- The 94 positive cross-interval correlation tests are one-sided; the
  corresponding two-sided nonzero count is 89. These conventions must remain
  explicit in reporting.
