#!/bin/bash
#SBATCH --job-name=protein_localization_generalized
#SBATCH --partition=short
#SBATCH --time=08:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=1
#SBATCH --chdir=/n/scratch/users/g/gak638/backup/reml/GCTA
#SBATCH --output=/n/scratch/users/g/gak638/backup/reml/GCTA/proteomic_localization_5fold_generalized/logs/%A_%a.out
#SBATCH --error=/n/scratch/users/g/gak638/backup/reml/GCTA/proteomic_localization_5fold_generalized/logs/%A_%a.err

set -euo pipefail

module load gcc/14.2.0
module load R/4.4.2
export R_LIBS_USER=/n/groups/price/gaspard/SOFTWARES/R_4.4.2/libs/

BASE="/n/scratch/users/g/gak638/backup/reml/GCTA"
SCRIPT="/n/groups/price/gaspard/UKBiobank/scripts/GCTA_localization/run_proteomic_localization_5fold_generalized.R"
ICD_LIST="${ICD_LIST:-/n/groups/price/gaspard/UKBiobank/code_data/manuscript_analysis_availability/ICDs_missing_proteomic_localization_target_prevalent_only.txt}"
OUT_ROOT="${OUT_ROOT:-${BASE}/proteomic_localization_5fold_generalized}"

RANKING_METHOD="${RANKING_METHOD:-global_blup}"
CLUSTER_LINKAGE="${CLUSTER_LINKAGE:-average}"
CLUSTER_CORR_THRESHOLD="${CLUSTER_CORR_THRESHOLD:-0.1}"
CLUSTER_RANK_METRIC="${CLUSTER_RANK_METRIC:-h2_obs}"  # legacy cluster_reml only
ENET_ALPHA_GRID="${ENET_ALPHA_GRID:-0,0.025,0.05,0.1,0.2,0.35,0.5,0.7,0.9}"
ENET_INNER_FOLDS="${ENET_INNER_FOLDS:-5}"
ENET_SEED="${ENET_SEED:-20260910}"
BOOTSTRAP_REPS="${BOOTSTRAP_REPS:-1000}"

mkdir -p "${OUT_ROOT}/logs"

case "${RANKING_METHOD}" in
  global_blup|global_enet|cluster_enet|cluster_reml) ;;
  *)
    echo "ERROR: RANKING_METHOD must be global_blup, global_enet, or cluster_enet (cluster_reml is legacy)" >&2
    exit 1
    ;;
esac
if [[ "${CLUSTER_LINKAGE}" != "average" && "${CLUSTER_LINKAGE}" != "complete" ]]; then
  echo "ERROR: CLUSTER_LINKAGE must be average or complete" >&2
  exit 1
fi

# Every method needs held-out full-proteome caches for the common downstream
# localization evaluation. global_blup/global_enet/cluster_enet also need the
# 80% full-proteome spectral cache; the ENET methods use it to obtain the
# disease/fold-specific REML noise-to-signal penalty.
for FOLD in 1 2 3 4 5; do
  TEST_CACHE="${OUT_ROOT}/_common_5fold_cache/heldout20_fold${FOLD}_feature_spectral.rds"
  if [[ ! -s "${TEST_CACHE}" ]]; then
    echo "ERROR: missing ${TEST_CACHE}" >&2
    echo "Build common caches first:" >&2
    echo "Rscript ${SCRIPT} --prepare_cache --out_root ${OUT_ROOT}" >&2
    exit 1
  fi

  if [[ "${RANKING_METHOD}" == "global_blup" || "${RANKING_METHOD}" == "global_enet" || "${RANKING_METHOD}" == "cluster_enet" ]]; then
    TRAIN_CACHE="${OUT_ROOT}/_common_5fold_cache/training80_fold${FOLD}_feature_spectral.rds"
    if [[ ! -s "${TRAIN_CACHE}" ]]; then
      echo "ERROR: missing ${TRAIN_CACHE}" >&2
      echo "Build common caches first:" >&2
      echo "Rscript ${SCRIPT} --prepare_cache --out_root ${OUT_ROOT}" >&2
      exit 1
    fi
  fi
done

if [[ "${RANKING_METHOD}" == "cluster_enet" || "${RANKING_METHOD}" == "cluster_reml" ]]; then
  THRESHOLD_TAG=$(printf "%.3f" "${CLUSTER_CORR_THRESHOLD}" | tr '.' 'p')
  CLUSTER_FILE="${OUT_ROOT}/_common_cluster_cache/protein_clusters_${CLUSTER_LINKAGE}_absr${THRESHOLD_TAG}.tsv"
  if [[ ! -s "${CLUSTER_FILE}" ]]; then
    echo "ERROR: missing protein-cluster assignment ${CLUSTER_FILE}" >&2
    echo "Build the fixed disease-independent clusters once with:" >&2
    echo "Rscript ${SCRIPT} --prepare_clusters --out_root ${OUT_ROOT} --cluster_linkage average --cluster_corr_threshold 0.1" >&2
    exit 1
  fi
fi

LINE="${SLURM_ARRAY_TASK_ID}"
CODE="$(sed -n "${LINE}p" "${ICD_LIST}" | awk '$1 ~ /^[A-Z][0-9][0-9]$/ {print $1}')"
if [[ -z "${CODE}" ]]; then
  echo "ERROR: no valid ICD code at line ${LINE} of ${ICD_LIST}" >&2
  exit 1
fi

SAMPLE_TABLE="${BASE}/complete_icd_audit/per_icd/${CODE}/integrated_sample_information.tsv"
if [[ ! -s "${SAMPLE_TABLE}" ]]; then
  echo "ERROR: missing integrated sample table ${SAMPLE_TABLE}" >&2
  exit 1
fi

echo "============================================================"
echo "Generalized 5-fold proteomic localization"
echo "ICD code:               ${CODE}"
echo "Ranking method:          ${RANKING_METHOD}"
echo "Cluster linkage:         ${CLUSTER_LINKAGE}"
echo "Cluster |r| cut:          ${CLUSTER_CORR_THRESHOLD}"
echo "ENET alpha grid:         ${ENET_ALPHA_GRID}"
echo "ENET inner folds:        ${ENET_INNER_FOLDS}"
echo "Output root:             ${OUT_ROOT}"
echo "Host:                    $(hostname)"
echo "Start:                   $(date)"
echo "============================================================"

/usr/bin/time -v \
Rscript "${SCRIPT}" \
  --code "${CODE}" \
  --sample_table "${SAMPLE_TABLE}" \
  --out_root "${OUT_ROOT}" \
  --ranking_method "${RANKING_METHOD}" \
  --cluster_linkage "${CLUSTER_LINKAGE}" \
  --cluster_corr_threshold "${CLUSTER_CORR_THRESHOLD}" \
  --cluster_rank_metric "${CLUSTER_RANK_METRIC}" \
  --enet_alpha_grid "${ENET_ALPHA_GRID}" \
  --enet_inner_folds "${ENET_INNER_FOLDS}" \
  --enet_seed "${ENET_SEED}" \
  --bootstrap_reps "${BOOTSTRAP_REPS}"

echo "============================================================"
echo "Finished ICD: ${CODE}"
echo "End:          $(date)"
echo "============================================================"

# One-time preparation:
#   Rscript ${SCRIPT} --prepare_cache --out_root ${OUT_ROOT}
#   Rscript ${SCRIPT} --prepare_clusters --out_root ${OUT_ROOT} \
#     --cluster_linkage average --cluster_corr_threshold 0.1
#
# Primary three-method comparison:
#   N=$(wc -l < ${ICD_LIST})
#   sbatch --array=1-${N} --export=ALL,RANKING_METHOD=global_blup \
#     /n/groups/price/gaspard/UKBiobank/scripts/GCTA_localization/proteomic_localization_5fold_generalized_array.sh
#   sbatch --array=1-${N} --export=ALL,RANKING_METHOD=global_enet \
#     /n/groups/price/gaspard/UKBiobank/scripts/GCTA_localization/proteomic_localization_5fold_generalized_array.sh
#   sbatch --array=1-${N} --export=ALL,RANKING_METHOD=cluster_enet,CLUSTER_LINKAGE=average,CLUSTER_CORR_THRESHOLD=0.1 \
#     /n/groups/price/gaspard/UKBiobank/scripts/GCTA_localization/proteomic_localization_5fold_generalized_array.sh
