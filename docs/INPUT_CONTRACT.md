# Private input contract

Use an approved UK Biobank environment. The repository contains no participant records, fitted objects, genotype files or project data exports.

The core bundle builder accepts these files, all constructed locally.

| Input | Required contents |
| --- | --- |
| Protein matrix | Numeric R matrix of the 2,923 standardized assays, participant IDs as row names, assay names as column names; may include extra participants. The resampling file defines the analysis cohort, and the bundle records its protein-row map. |
| Shared covariates | TSV keyed by `eid`, with the intercept, `AGE`, BMI, categorical design columns and blood-cell PCs. The fit adds centered age squared. |
| Medications | TSV keyed by `eid`, with named binary product and derived medication indicators |
| Phenotypes | TSV with `eid`, three-character `code`, `C0`, `C5`, `C10`. Use the study's 183-day baseline definition. |
| Resampling | TSV keyed by `eid` defining the frozen analysis cohort, with `fold` (1–5) and `group` (1–50) |
| Selected medication classes | TSV with `ICD10`, `drug_class` and `panel_indicator`. Each class is the union of its members. |

For an exact rerun, all analyses must use the same cohort selection, feature definitions and resampling assignments. A valid layout alone does not establish that these inputs match the manuscript. The Fig. 5 workflows also require the SNP matrix or spectrum and the matched-cohort geometries documented in the workflow map. Cross-population and published-score analyses additionally require harmonized public weights and an authorized evaluation cohort.
