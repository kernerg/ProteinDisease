# Sourced by the package launcher; optional experiment only.
step_41h() {
 local action="$1" tag="${2:-}"; shift 2
 [[ "$tag" =~ ^[A-Za-z0-9_-]+$ ]] || { echo 'Supply a run tag, e.g. pilot_v1' >&2; return 2; }
 load_environment
 local driver="${PACKAGE_ROOT}/workflow/prediction/hybrid_pilot/pilot.R"
 if [[ "$action" == submit ]]; then
  Rscript --vanilla "$driver" "$CONFIG" check "$tag"
  local codes=("$@")
  if [[ ${#codes[@]} -eq 0 ]]; then
   while IFS= read -r code; do codes+=("$code"); done < <(tail -n +2 "${RESULTS_ROOT}/Prediction/secondary/hybrid_pilot/${tag}/planned_diseases.tsv")
  fi
  for code in "${codes[@]}"; do
   require_code "$code"
   grep -Fxq "$code" "${RESULTS_ROOT}/Prediction/secondary/hybrid_pilot/${tag}/planned_diseases.tsv" || { echo "Not in frozen plan: $code" >&2; return 2; }
   [[ -f "${RESULTS_ROOT}/Prediction/secondary/hybrid_pilot/${tag}/${code}/COMPLETE" ]] && continue
   sbatch --partition=medium --cpus-per-task=4 --mem=64G --time=5-00:00:00 --job-name="PD_Hybrid_${code}" --output="${RESULTS_ROOT}/Prediction/secondary/hybrid_pilot/${tag}/${code}_%j.log" "${PACKAGE_ROOT}/workflow/prediction/hybrid_pilot/batch.sh" "${PACKAGE_ROOT}" "$tag" "$code"
  done
 elif [[ "$action" == run || "$action" == collect ]]; then
  [[ -n "${SLURM_JOB_ID:-}" && "$(hostname -s)" == compute-* ]] || { echo 'Use an O2 compute allocation for run/collect.' >&2; return 2; }
  Rscript --vanilla "$driver" "$CONFIG" "$action" "$tag" "$@"
 else
  Rscript --vanilla "$driver" "$CONFIG" "$action" "$tag" "$@"
 fi
}
