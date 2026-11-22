#!/usr/bin/env bash
# Run syntax checks without loading private inputs or fitting models.
set -euo pipefail
cd "$(dirname "$0")/.."
Rscript --vanilla -e '
  files <- list.files(".", pattern="[.][Rr]$", recursive=TRUE, full.names=TRUE)
  for (file in files) parse(file)
  cat(length(files), "R scripts parsed\n")
'
while IFS= read -r -d '' file; do bash -n "$file"; done < <(find . -name '*.sh' -print0)
python3 - <<'PY'
import ast
from pathlib import Path
for file in Path(".").rglob("*.py"):
    ast.parse(file.read_text(), filename=str(file))
print("Shell and Python syntax checks passed")
PY
