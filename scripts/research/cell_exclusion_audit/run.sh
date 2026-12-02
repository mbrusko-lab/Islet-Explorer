#!/usr/bin/env bash
# Run from the repository root. These jobs read the native project and archive.
set -euo pipefail
audit=scripts/research/cell_exclusion_audit
runtime=${AUDIT_PYTHON:-/home/smith6jt/IO60panc2nd/Islet-Explorer-Senior-v3/.venv/bin/python}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
bash "$audit/read_native.sh"
for stage in native ledger upstream historical margins sensitivity panels image_test near_cutoff summaries marker_evidence examples figures; do
    "$runtime" "$audit/$stage.py"
done
cp "$audit/review.html" output/cell_exclusion_audit_20261202/review/index.html
"$runtime" "$audit/verify.py"
