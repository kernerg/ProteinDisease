#!/usr/bin/env bash

pdp_find_package_root(){
  local d="${1:-$PWD}"
  d="$(cd "$d" && pwd)"

  while [[ "$d" != "/" ]]; do
    if [[ -f "$d/config.R" && -f "$d/run_pipeline_step_by_step.sh" ]]; then
      printf '%s\n' "$d"
      return 0
    fi

    d="$(dirname "$d")"
  done

  echo "Could not locate ProteinDisease_Paper root" >&2
  return 1
}

set -euo pipefail

PACKAGE_ROOT="${PROTEINDISEASE_PAPER_PACKAGE_ROOT:-$(pdp_find_package_root "$(dirname "${BASH_SOURCE[0]:-$0}")")}"
CONFIG="${PACKAGE_ROOT}/config.R"
getcfg(){ Rscript --vanilla "${PACKAGE_ROOT}/workflow/legacy/R/00_config_value.R" "${CONFIG}" "$1"; }

SOURCE_DATA_ROOT="$(getcfg SOURCE_DATA_ROOT)"
RAW_DATA_ROOT="$(getcfg RAW_DATA_ROOT)"

LEGACY_CZ_ROOT="${CZ_LEGACY_ROOT:-/n/groups/price/gaspard/UKBiobank/comparison_cz}"
LEGACY_UKB_DATA="${CZ_LEGACY_UKB_DATA:-/n/groups/price/gaspard/UKBiobank/ukb_projects_data}"

DEST="${RAW_DATA_ROOT}/reference/carrasco_zanini_2024"
MAN="${SOURCE_DATA_ROOT}/manifest/reference/carrasco_zanini_2024"
mkdir -p "${DEST}" "${MAN}"

copy_frozen(){
  local src="$1" dst="$2"
  [[ -s "$src" ]] || { echo "ERROR: missing source: $src" >&2; exit 2; }
  if [[ -e "$dst" ]]; then
    local a b
    a=$(md5sum "$src" | awk '{print $1}')
    b=$(md5sum "$dst" | awk '{print $1}')
    [[ "$a" == "$b" ]] || { echo "ERROR: destination exists with different MD5: $dst" >&2; exit 2; }
    echo "Already frozen: $dst"
  else
    cp -av "$src" "$dst"
  fi
}

# Published Carrasco-Zanini supplementary workbook. Supplementary Table 19
# contains the disease-specific protein IDs and published model weights.
copy_frozen \
  "${LEGACY_CZ_ROOT}/cz_supp_tables.xlsx" \
  "${DEST}/cz_supp_tables.xlsx"

# General ICD reference table used only for deterministic CZ-name -> ICD3
# harmonization and labels.
copy_frozen \
  "${LEGACY_UKB_DATA}/ukb31063.ICD10_phenotypes.both_sexes.summary.tsv" \
  "${RAW_DATA_ROOT}/reference/ukb31063.ICD10_phenotypes.both_sexes.summary.tsv"

# Optional historical manual overrides.  The main harmonization choices are
# encoded explicitly in 01_build_cz_reference.R; these files are retained only
# if they existed in the legacy project.
for f in cz_to_icd_manual_mapping.tsv cz_protein_manual_mapping.tsv; do
  if [[ -s "${LEGACY_CZ_ROOT}/${f}" ]]; then
    copy_frozen "${LEGACY_CZ_ROOT}/${f}" "${DEST}/${f}"
  fi
done

{
  printf 'file\tmd5\tsource\n'
  for f in "${DEST}"/* "${RAW_DATA_ROOT}/reference/ukb31063.ICD10_phenotypes.both_sexes.summary.tsv"; do
    [[ -f "$f" ]] || continue
    printf '%s\t%s\t%s\n' \
      "$f" \
      "$(md5sum "$f" | awk '{print $1}')" \
      "frozen_copy"
  done
} > "${MAN}/source_manifest.tsv"

printf 'imported_at\t%s\n' "$(date -Is)" > "${MAN}/IMPORT_COMPLETE"

echo "CZ reference sources frozen under: ${DEST}"
