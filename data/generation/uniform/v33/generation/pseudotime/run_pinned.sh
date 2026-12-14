#!/usr/bin/env bash
# Fit the balanced pseudotime, its guards and the display graph in the pinned runtime image, without network.
# V33_PSEUDOTIME is the fit's directory (run_pseudotime.sh); the producer is this checkout's committed one.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../../../../.." && pwd)
base=${V33_PSEUDOTIME:?V33_PSEUDOTIME is not set}
image=e14329ba52d81dc85f65e6fd13023a8bb0ac47cbfd9ee37c04ad8681ea4068c2
mkdir -p "$base/analysis/fit"
source_sha=$(awk '$2 == "analysis-source/barlow_islet_features.csv" {print $1}' "$base/inputs.sha256")
[ -n "$source_sha" ] || { echo "inputs.sha256 lacks the source table" >&2; exit 1; }
exec podman run --rm --network none --read-only --userns=keep-id --user "$(id -u):$(id -g)" \
  --tmpfs /tmp:rw,exec,size=4g --env HOME=/tmp --env NUMBA_CACHE_DIR=/tmp/numba --env MPLCONFIGDIR=/tmp/mpl \
  --env OMP_NUM_THREADS=1 --env OPENBLAS_NUM_THREADS=1 --env NUMBA_NUM_THREADS=1 --env MKL_NUM_THREADS=1 \
  --env BALANCED_WORKERS="${BALANCED_WORKERS:-14}" --env SOURCE_SHA256="$source_sha" \
  --volume "$base/analysis-source/barlow_islet_features.csv:/source/barlow_islet_features.csv:ro" \
  --volume "$repo/data/generation/uniform/balanced_pseudotime.py:/producer/balanced_pseudotime.py:ro" \
  --volume "$here:/scripts:ro" \
  --volume "$base/analysis/fit:/results:rw" \
  --entrypoint /bin/bash "$image" /data/generation/run_fits.sh
