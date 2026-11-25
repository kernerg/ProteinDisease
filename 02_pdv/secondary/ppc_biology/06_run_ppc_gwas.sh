#!/usr/bin/env bash
#SBATCH --job-name=PD_PPC_GWAS
#SBATCH --partition=short
#SBATCH --array=1-440%40
#SBATCH --cpus-per-task=1
#SBATCH --mem=23G
#SBATCH --time=02:00:00
set -euo pipefail
HERE="${PD_EXPANDED_CODE_ROOT:?Source tools/configure.sh}/02_pdv/secondary/ppc_biology"; CONFIG="$HERE/config.R"; PARENT="$PD_EXPANDED_CODE_ROOT"
getcfg(){ Rscript "$PARENT/tools/read_config_value.R" "$CONFIG" "$1"; }
PLINK2="$(getcfg ANNEX_PLINK2)"; GENO="$(getcfg ANNEX_HM3_PGEN_DIR)"; ROOT="$(getcfg ANNEX_PPC_GWAS_ROOT)"; IN="$ROOT/inputs"
[[ -s "$IN/COMPLETE" ]] || { echo "Run 01_ppc_gwas_prepare first" >&2; exit 2; }
t=$((SLURM_ARRAY_TASK_ID-1)); model_i=$((t/220)); within=$((t%220)); ppc=$((within/22+1)); chr=$((within%22+1)); PPC="PPC${ppc}"
if [[ $model_i -eq 0 ]]; then MODEL=no_covariates; else MODEL=full_non_disease_covariates; fi
OUT="$ROOT/$MODEL"; mkdir -p "$OUT"
cmd=("$PLINK2" --pfile "$GENO/ukb_imp_chr${chr}_v3_hm3" --pheno "$IN/PPC1_PPC10.pheno.tsv" --pheno-name "$PPC" --no-input-missing-phenotype)
if [[ "$MODEL" == no_covariates ]]; then
  "${cmd[@]}" --glm allow-no-covars hide-covar --out "$OUT/${PPC}.chr${chr}"
else
  NAMES=$(paste -sd, "$IN/full_non_disease_covariate_names.txt")
  "${cmd[@]}" --covar "$IN/full_non_disease_covariates.tsv" --covar-name "$NAMES" --glm hide-covar --out "$OUT/${PPC}.chr${chr}"
fi
