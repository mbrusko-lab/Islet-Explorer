#!/usr/bin/env bash
# Run the v33 generation chain into a new V33_RUN, in the order and with the concurrency of the December 4 recompute
# (output/v33_recompute_20261204), with the object call after the exclusion freeze. Usage: run_generation.sh [first-step].
# V33_OBJECT_RULE is served (keep the served classes, which must reproduce the served generation) or qc-endocrine
# (the owner's rule of 2026-12-07; see endocrine_object_call.py). Environment and checks: README.md.
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd -- "$here/../../../.." && pwd)"
: "${V33_RUN:?V33_RUN is not set}" "${V33_DATA_CHECKOUT:?V33_DATA_CHECKOUT is not set}"
: "${V33_WORK_CHECKOUT:?V33_WORK_CHECKOUT is not set}"
: "${V33_TYPING_PYTHON:?V33_TYPING_PYTHON is not set}" "${V33_NATIVE_PYTHON:?V33_NATIVE_PYTHON is not set}"
case "${V33_OBJECT_RULE:?V33_OBJECT_RULE (served or qc-endocrine) is not set}" in
  served|qc-endocrine) ;;
  *) echo "Unknown V33_OBJECT_RULE: $V33_OBJECT_RULE" >&2; exit 1 ;;
esac
app_rev=${V33_APP_SOURCE_REV:-2708fe802e76256c3bcbaa3f8ce554f747677c13}
from=${1:-1}

export PYTHONPATH="$here${PYTHONPATH:+:$PYTHONPATH}" PYTHONDONTWRITEBYTECODE=1 PYTHONWARNINGS=ignore::FutureWarning
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 NUMBA_NUM_THREADS=1
# harmonypy 0.2.0 runs on CUDA whenever torch sees a GPU, and the GPU result differs from the CPU result the served
# generation used (X_protein_pca by up to 5.1), which changes the protein UMAP and Leiden. Keep the GPU hidden.
export CUDA_VISIBLE_DEVICES=

checkout() {  # code checkouts the December 4 run imported unchanged, at fixed revisions
  local dir=$1 rev=$2
  [ "$(git --no-optional-locks -C "$dir" rev-parse HEAD)" = "$rev" ] || { echo "$dir is not at $rev" >&2; exit 1; }
  [ -z "$(git --no-optional-locks -C "$dir" status --porcelain --untracked-files=no)" ] ||
    { echo "$dir has local changes" >&2; exit 1; }
}
checkout "$V33_DATA_CHECKOUT/output/v33_registered_ki67_20261203/release/app-src" 2555aad81284bac980b84f111d009a7e21c99c61
checkout "$V33_DATA_CHECKOUT/tmp/pubapp-endocrine-core-eligibility" 5d4a7f6992cf7d45887e6bd6c1514bc7a7bf79e4

# The code revision of this run. The owner's rule runs from committed code only (plan decision 7).
code_paths=("$here" "$repo/data/generation/uniform/v33/endocrine_object_call.py" "$repo/data/generation/uniform/v33/core_crosswalk.py"
  "$repo/data/generation/uniform/v33/reviewed_geometry.py"
  "$repo/data/generation/uniform/v33/object_geometry.py"
  "$repo/data/generation/uniform/v33/image_edge.py" "$repo/data/generation/uniform/v33/correct_image_edge.py"
  "$repo/data/generation/uniform/v33/image_edge_corrections.json" "$repo/data/generation/uniform/v33/measure_valid_data.py"
  "$repo/data/generation/uniform/v33/staining_artifact_objects.csv"
  "$repo/data/generation/uniform/verified_label_counts.py" "$repo/pubapp/config/v33_cell_labels.json")
dirty=$(git --no-optional-locks -C "$repo" status --porcelain -- "${code_paths[@]}")
if [ "$V33_OBJECT_RULE" = qc-endocrine ] && [ -n "$dirty" ]; then
  echo "Uncommitted generation code; the owner's rule runs from committed code only:" >&2; echo "$dirty" >&2; exit 1
fi

if [ "$from" -eq 1 ]; then
  : "${V33_BENCHMARK:?V33_BENCHMARK (the preflight geometry benchmark JSON to bind) is not set}"
  [ ! -e "$V33_RUN" ] || { echo "$V33_RUN exists; a generation is written into a new directory" >&2; exit 1; }
  # On December 4 these step folders also held the step scripts, so they existed before their steps ran.
  mkdir -p "$V33_RUN/logs" "$V33_RUN/preflight" "$V33_RUN/spatial_delta" "$V33_RUN/geometry-build"
  cp -- "$V33_BENCHMARK" "$V33_RUN/preflight/geometry-benchmark.json"
  { echo "rule=$V33_OBJECT_RULE"; echo "revision=$(git --no-optional-locks -C "$repo" rev-parse HEAD)"
    echo "uncommitted:"; echo "$dirty"; } > "$V33_RUN/logs/code-revision.txt"
  git -C "$repo" worktree add --detach "$V33_RUN/app-source" "$app_rev"
else
  # A resumed run records the code revision its remaining steps run from, under the rule it started with.
  grep -qx "rule=$V33_OBJECT_RULE" "$V33_RUN/logs/code-revision.txt" ||
    { echo "$V33_RUN was started under another rule" >&2; exit 1; }
  { echo "resumed at step $from on $(date -Is)"; echo "revision=$(git --no-optional-locks -C "$repo" rev-parse HEAD)"
    echo "uncommitted:"; echo "$dirty"; } >> "$V33_RUN/logs/code-revision.txt"
fi
checkout "$V33_RUN/app-source" "$(git -C "$repo" rev-parse "$app_rev^{commit}")"
logs=$V33_RUN/logs
n=0
step() { n=$((n+1)); local name=$1; shift; if [ $n -lt "$from" ]; then return; fi
  echo "$(date -Is) START $n $name"; local s=$SECONDS
  if "$@" > "$logs/$n-$name.log" 2>&1; then echo "$(date -Is) DONE $n $name $((SECONDS-s))s"
  else echo "$(date -Is) FAIL $n $name (see logs/$n-$name.log)"; exit 1; fi; }
# The donor app producer polls for each donor's component_counts, which the geometry build writes, so it runs
# concurrently with the geometry steps and is joined before the current cell profiles (as on December 4).
bg=
stop_bg() { if [ -n "$bg" ]; then pkill -P "$bg" 2>/dev/null || true; kill "$bg" 2>/dev/null || true; fi; }
trap stop_bg EXIT
bgstep() { n=$((n+1)); local name=$1; shift; if [ $n -lt "$from" ]; then return; fi
  echo "$(date -Is) START $n $name (concurrent with the next steps)"
  ( s=$SECONDS; if "$@" > "$logs/$n-$name.log" 2>&1; then echo "$(date -Is) DONE $n $name $((SECONDS-s))s"
    else echo "$(date -Is) FAIL $n $name (see logs/$n-$name.log)"; exit 1; fi ) &
  bg=$!; }
join() { if [ -n "$bg" ]; then local pid=$bg; bg=; wait "$pid"; fi; }

py=$V33_TYPING_PYTHON
r=$here/recompute
step exclusion-freeze "$py" "$r/exclusion_gate.py" --freeze
ki67=$V33_DATA_CHECKOUT/output/v33_registered_ki67_20261203
# The edge of each image: the visible field of the 2026-12-02 edge audit, cut on an image whose channels do not hold
# valid data up to it to where they do (image_edge.py, image_edge_corrections.json). The served rule keeps the
# audit's field on every image.
corrections=()
if [ "$V33_OBJECT_RULE" = qc-endocrine ]; then
  corrections=(--corrections "$repo/data/generation/uniform/v33/image_edge_corrections.json")
fi
step image-edge "$py" "$repo/data/generation/uniform/v33/correct_image_edge.py" \
  --audit "$V33_WORK_CHECKOUT/output/full_dataset_v33_consolidation_20261202/image-edge" --out "$V33_RUN/image_edge" \
  "${corrections[@]}"
# The owner's rule gives a counted Single whose outline holds other cells its one qualifying cell's whole-cell
# outline, read from the served QuPath project. The served rule keeps every outline; the step keeps its number.
# The image edge decides which objects are cut by it: each object's own outline and cells against the run's visible
# image field (image_edge.py; owner, 2026-12-08).
outlines=()
if [ "$V33_OBJECT_RULE" = qc-endocrine ]; then
  : "${V33_QUPATH:?V33_QUPATH (the QuPath launcher) is not set}"
  step cell-outlines "$py" "$here/qupath/cell_outlines.py" --inventory "$ki67/typing/inventory" \
    --vocabulary "$repo/pubapp/config/v33_cell_labels.json" --geometry-run "$ki67/deployment"
  # Objects the owner identifies as staining artifacts have no class (owner, 2026-12-08).
  outlines=(--cell-outlines "$V33_RUN/cell_outlines" --geometry "$ki67/deployment/scientific/geometry"
    --image-edge "$V33_RUN/image_edge" --staining-artifacts "$repo/data/generation/uniform/v33/staining_artifact_objects.csv")
else
  n=$((n+1))
fi
reviewed=()
if [[ -n "${V33_REVIEWED_GEOMETRY:-}" || -n "${V33_REVIEWED_GEOMETRY_SHA256:-}" ]]; then
  reviewed=(--reviewed-geometry "${V33_REVIEWED_GEOMETRY:?}" --reviewed-geometry-sha256 "${V33_REVIEWED_GEOMETRY_SHA256:?}")
fi
step object-call "$py" "$repo/data/generation/uniform/v33/endocrine_object_call.py" --inventory "$ki67/typing/inventory" \
  --objects "$ki67/deployment/scientific/objects" --roster "$V33_RUN/retired_clusters.csv" \
  --vocabulary "$repo/pubapp/config/v33_cell_labels.json" --rule "$V33_OBJECT_RULE" "${outlines[@]}" "${reviewed[@]}" \
  --out "$V33_RUN/object_call"
if [ "${V33_GEOMETRY_PREVIEW_ONLY:-0}" = "1" ]; then
  step geometry-preview bash "$here/prepare_geometry_preview.sh"
  echo "$(date -Is) STOP after preview; no spatial recompute was run"
  exit 0
fi
step spatial-delta "$py" "$r/spatial_delta/build_spatial_delta.py"
step recompute bash "$r/data/generation/scientific/recompute.sh"
step cell-profiles-baseline "$py" "$r/data/generation/workbook_cell_profiles.py" baseline
bgstep app-source-donors "$py" "$r/data/generation/app_source_donors.py"
step geometry-build "$py" "$r/geometry-build/build_geometry_sources.py" build
step geometry-official "$py" "$r/geometry-build/build_geometry_sources.py" official
step cache-pack "$py" "$r/geometry-build/cache.py" pack
step cache-audit "$py" "$r/geometry-build/cache.py" audit
step cache-seal "$py" "$r/geometry-build/cache.py" seal
join
step cell-profiles-current "$py" "$r/data/generation/workbook_cell_profiles.py" current
step compile-app-source "$py" "$r/data/generation/compile_app_source.py"
step leiden-sensitivity "$py" "$r/data/generation/workbook_leiden_sensitivity.py"
step pinned-trajectory bash "$r/data/generation/run_workbook_pinned.sh"
step donor-results "$py" "$r/data/generation/workbook_donor_results.py"
step bind-final "$py" "$r/data/generation/bind_final_source.py"
# verify_source_and_workbook.py stages the eight workbook tables into analysis-source, which the read-back reads.
step verify-source "$py" "$r/data/generation/verify_source_and_workbook.py"
step workbook-readback "$V33_NATIVE_PYTHON" "$r/data/generation/scientific/workbook_readback.py"
echo "$(date -Is) ALL DONE"
