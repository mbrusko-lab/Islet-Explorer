#!/usr/bin/env bash
set -eu
n=$(realpath "${V33_RUN:?V33_RUN is not set}")
here=$(realpath "$(dirname "$0")")
# The counted Islets and Clusters of the object call (object_calls.py), which the producer checks its input against: an
# object cut by the acquisition edge is not served.
owners=$(PYTHONPATH="$here/../.." "${V33_TYPING_PYTHON:?V33_TYPING_PYTHON is not set}" -c 'import object_calls; print(object_calls.counted_owners())')
app_python="$n/app-source/pubapp/python"
if [[ ! -d "$app_python" ]]; then
  app_python="$n/app-source/app/shiny_app/python"
fi
[[ -d "$app_python" ]] || { echo "Pinned app source has no supported Python runtime layout." >&2; exit 1; }
podman run --rm --network none --read-only --userns=keep-id --user 1001:1001 --tmpfs /tmp:rw,exec,size=3g \
  --env HOME=/tmp --env NUMBA_CACHE_DIR=/tmp/numba --env MPLCONFIGDIR=/tmp/mpl \
  --env OPENBLAS_NUM_THREADS=1 --env OMP_NUM_THREADS=1 --env NUMBA_NUM_THREADS=1 --env MKL_NUM_THREADS=1 \
  --env V33_OWNER_OBJECTS="$owners" --env ISLET_DATA_ROOT=/source --volume "$n/analysis-source/barlow_islet_features.csv:/source/barlow_islet_features.csv:ro" \
  --volume "$n/retired_clusters.csv:/inputs/retired_clusters.csv:ro" --volume "$app_python:/app-python:ro" \
  --volume "$here/workbook_pinned_trajectory.py:/producer.py:ro" --volume "$n/analysis:/results:rw" \
  --entrypoint /opt/islet-explorer-py/bin/python e14329ba52d81dc85f65e6fd13023a8bb0ac47cbfd9ee37c04ad8681ea4068c2 /producer.py
