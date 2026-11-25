# Laboratory context in Supplementary Figure 3

The original R figure script now reads a seven-block leave-one-block-out
analysis, including laboratory factors. All rows of panel a and total measured
R2 are re-estimated together on common complete cases. The laboratory row uses
exactly the same incremental R2 definition as the other rows, with no asterisk.
Panel b re-ranks the original complete individual-variable association scan
plus the laboratory scan; laboratory variables can enter its top-two labels.

The analysis preserves the original natural-PPC cohort, variable eligibility,
linear numerical terms, categorical encoding and complete-case rules. It does
not substitute the 31,082-person paper subset or add a different core design.
An original six-block replay is checked against the retained figure before
rendering. No previous results are overwritten.

`matched_analysis.R matched_config.R` must run on an O2 compute node; the
included run script requests 4 CPUs, 24 GB and 45 minutes. All assessment and Olink metadata paths now resolve within SourceData, as listed
in docs/SOURCE_DATA_SIMULATIONS_PDV.tsv. The staging receipt records their hashes.
Reagent lots are audited and excluded if invariant or excessively missing.

Plotting: Rscript figures/supplementary/legacy/50_ED2_PPC_architecture_biology.R
DERIVED_DIR OUTPUT_DIR MATCHED_RESULTS_DIR figures/R/main_figure_style.R
The derived directory also requires the original full individual-variable table
`SuppTable_PPC_covariate_associations.tsv` alongside the ED1/ED2 tables.

The previous partial-R2 PDF-overlay edits are superseded and are not used.
