#!/usr/bin/env bash
# The balanced pseudotime of a finished generation (method nd_reference_balanced_percentile, approved 2026-12-04):
# its starting tables, the fit in the pinned image, the registered workbook tables, the producer-free check and the
# base-R reconstruction. See README.md ("Balanced pseudotime").
#
# Environment: the generation's variables (V33_RUN, V33_DATA_CHECKOUT, V33_WORK_CHECKOUT, V33_TYPING_PYTHON) and
# optionally V33_PSEUDOTIME, the new directory the fit is written into (default: V33_RUN/pseudotime).
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../../../../.." && pwd)
: "${V33_RUN:?}" "${V33_DATA_CHECKOUT:?}" "${V33_WORK_CHECKOUT:?}" "${V33_TYPING_PYTHON:?}"
export V33_PSEUDOTIME=${V33_PSEUDOTIME:-$V33_RUN/pseudotime}
[ ! -e "$V33_PSEUDOTIME" ] || { echo "$V33_PSEUDOTIME exists; the fit is written into a new directory" >&2; exit 1; }

# Committed code only, as for the generation.
code=("$here" "$here/../roots.py" "$here/../object_calls.py" "$here/../recompute/data/generation/workbook_donor_results.py"
  "$repo/data/generation/uniform/balanced_pseudotime.py" "$repo/data/generation/uniform/reconstruct_balanced_pseudotime.R")
dirty=$(git --no-optional-locks -C "$repo" status --porcelain -- "${code[@]}")
[ -z "$dirty" ] || { echo "Uncommitted pseudotime code:" >&2; echo "$dirty" >&2; exit 1; }
mkdir -p "$V33_PSEUDOTIME/logs"
git --no-optional-locks -C "$repo" rev-parse HEAD > "$V33_PSEUDOTIME/logs/code-revision.txt"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 NUMBA_NUM_THREADS=1

step() { local name=$1; shift; echo "$(date -Is) START $name"; local s=$SECONDS
  if "$@" > "$V33_PSEUDOTIME/logs/$name.log" 2>&1; then echo "$(date -Is) DONE $name $((SECONDS-s))s"
  else echo "$(date -Is) FAIL $name (see logs/$name.log)"; exit 1; fi; }
analysis=$V33_PSEUDOTIME/analysis
step predecessor "$V33_TYPING_PYTHON" "$here/predecessor.py"
step fit bash "$here/run_pinned.sh"
step register "$V33_TYPING_PYTHON" "$here/register.py" register nd_reference_balanced_percentile
step verify "$V33_TYPING_PYTHON" "$here/verify_fit.py"
step reconstruct Rscript "$repo/data/generation/uniform/reconstruct_balanced_pseudotime.R" \
  --features "$V33_PSEUDOTIME/analysis-source/barlow_islet_features.csv" --objects "$analysis/workbook_object_scores.csv" \
  --donors "$analysis/workbook_donor_scores.csv" --ready "$analysis/workbook_ready.json" \
  --model "$analysis/workbook_model.csv" --out "$analysis/independent_reconstruction.json"
echo "$(date -Is) ALL DONE"
