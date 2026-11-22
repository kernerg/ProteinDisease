# Prepare study inputs

Start with authorized exports in SourceData. Set the two roots as described
in the main README, then edit the input filenames in `input_config.R` if your
exports have different names. The preparation code reads SourceData and
writes only to `shared/preparation/` under your results directory.

Run these stages in order on compute nodes:

```sh
bash 00_prepare/run.sh check
bash 00_prepare/run.sh proteins
bash 00_prepare/run.sh axes
bash 00_prepare/run.sh cohort
bash 00_prepare/run.sh geometry
```

- **Proteins:** transform, impute and standardize the measured proteome.
- **Axes:** calculate the natural protein principal components.
- **Cohort:** apply the study exclusions and construct shared covariates.
- **Geometry:** create the reusable protein representation for the original
  non-medication design. Disease-specific designs are handled downstream.

These entry points call the existing preparation implementation; they do
not introduce a new normalization or model. Its source replay under this
new output layout is still to be verified. Do not rerun completed preparation
merely to reorganize files.

Preparing the complete analysis bundle additionally requires cumulative
First Occurrence outcomes, medications and the frozen resampling map.
`tools/build_analysis_bundle.R` aligns these exports. Their complete raw-field
extraction and medication-selection route remains under migration; the
presence of an aligned bundle alone does not certify raw-to-paper reproduction.

The bundle builder uses the frozen resampling file to identify analysis
participants. Protein and other source exports can contain additional
participants. It preserves canonical protein order and stores row indices
into the existing standardized matrix, avoiding a duplicate cohort-sized
protein file. It rejects missing cohort participants, duplicate keys,
non-nested outcomes and attempts to overwrite an existing bundle. Its
synthetic alignment check is `tools/tests/check_bundle_alignment.R`. This
checks the assembly layer; upstream raw-field extraction still needs its
separate production-data replay.

## Use the supplied prepared SourceData

For this study, SourceData already contains the frozen analysis bundle and
reviewed medication membership. This is the shortest supported entry point:

```sh
Rscript tools/import_prepared_inputs.R "$PD_SOURCE_ROOT" \
  "$PD_SOURCE_ROOT/intermediate/medications/all_disease/inputs.rds" \
  "$PD_SOURCE_ROOT/intermediate/expanded_release/reference_inputs/design/selected_pooled_class_members.tsv" \
  "$PD_RUN_ROOT"
bash tools/prepare_run.sh \
  "$PD_SOURCE_ROOT/intermediate/expanded_release/reference_inputs/design/selected_pooled_class_members.tsv"
Rscript tools/verify_source_inputs.R "$PD_SOURCE_ROOT" "$PD_RUN_ROOT" "$PD_EXPANDED_CODE_ROOT"
```

This preserves the source cohort and resampling assignments. It is a
SourceData-to-analysis route, not a claim of rebuilding the prepared SourceData
from the original UK Biobank exports. The latter has separate preparation
entry points above. Import receipts and any relocated paths are saved in
`shared/intermediates/`; verification reports are saved in `provenance/source_chain/`.
