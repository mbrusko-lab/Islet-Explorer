#!/usr/bin/env bash
set -euo pipefail
scripts_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
run_dir="$(cd -- "${V33_RUN:?V33_RUN is not set}" && pwd)"
# The checkout holding this code: data/generation/uniform/v33/generation/recompute/data/generation/scientific.
repo_dir="$(cd -- "$scripts_dir/../../../../../../.." && pwd)"
if [[ -e "$run_dir/scientific/READY.json" ]]; then
    echo "This generation is sealed. Run the generation into a new V33_RUN to reproduce it (data/generation/uniform/v33/generation/README.md)." >&2
    exit 2
fi
native_python=${V33_NATIVE_PYTHON:?V33_NATIVE_PYTHON is not set}
typing_python=${V33_TYPING_PYTHON:?V33_TYPING_PYTHON is not set}
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 NUMBA_NUM_THREADS=1
"$native_python" "$scripts_dir/cohort.py" anatomy
"$native_python" "$scripts_dir/certify_typing.py"
"$typing_python" "$repo_dir/data/generation/uniform/verified_label_counts.py" "$run_dir/typing/READY.json" --output "$run_dir/typing/verified_label_counts.json"
"$native_python" "$scripts_dir/donor_tables.py"
"$native_python" "$scripts_dir/final_science.py" measurements
"$native_python" "$scripts_dir/final_science.py" combine
"$native_python" "$scripts_dir/final_science.py" verify
"$native_python" "$scripts_dir/verify_lymphatic_channels.py"
