#!/usr/bin/env bash
#SBATCH --job-name=PD_PPC_h2
#SBATCH --partition=short
#SBATCH --array=1-10%2
#SBATCH --cpus-per-task=4
#SBATCH --mem=100G
#SBATCH --time=12:00:00
set -euo pipefail
HERE="${PD_EXPANDED_CODE_ROOT:?Source tools/configure.sh}/02_pdv/secondary/ppc_biology"; CONFIG="$HERE/config.R"; PARENT="$PD_EXPANDED_CODE_ROOT"
export PROTEINDISEASE_PAPER_PACKAGE_ROOT="$CANONICAL_PAPER_ROOT"
getcfg(){ Rscript "$PARENT/tools/read_config_value.R" "$CONFIG" "$1"; }
ROOT="$(getcfg ANNEX_PPC_H2_ROOT)"; GRM="$(getcfg ANNEX_SNP_GRM)"; IN="$ROOT/inputs"; PPC="PPC${SLURM_ARRAY_TASK_ID:?}"
[[ -s "$IN/COMPLETE" ]] || { echo "Run 01_ppc_h2_prepare first" >&2; exit 2; }
OUT="$ROOT/$PPC"; mkdir -p "$OUT"
Rscript --vanilla - "$IN" "$PPC" "$OUT" <<'RS'
suppressPackageStartupMessages(library(data.table));a<-commandArgs(TRUE);inp<-a[1];ppc<-a[2];out<-a[3]
p<-fread(file.path(inp,'PPC1_PPC10.pheno.tsv'));q<-fread(file.path(inp,'PPC1_PPC10.qcovar.tsv'));c<-fread(file.path(inp,'PPC1_PPC10.covar.tsv'))
fwrite(p[,.(FID,IID,phenotype=get(ppc))],file.path(out,paste0(ppc,'.pheno')),sep='\t',col.names=FALSE)
fwrite(q,file.path(out,paste0(ppc,'.qcovar')),sep='\t',col.names=FALSE)
fwrite(c,file.path(out,paste0(ppc,'.covar')),sep='\t',col.names=FALSE)
RS
gcta64 --grm "$GRM" --pheno "$OUT/$PPC.pheno" --qcovar "$OUT/$PPC.qcovar" --covar "$OUT/$PPC.covar" --reml --thread-num "${SLURM_CPUS_PER_TASK}" --out "$OUT/$PPC"
[[ -s "$OUT/$PPC.hsq" ]] || { echo "Missing hsq" >&2; exit 1; }
touch "$OUT/COMPLETE"
