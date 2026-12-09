#!/usr/bin/env bash
# Build the read-only neighbor and geometry proposal artifacts for an existing generation.
set -euo pipefail

here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd -- "$here/../../../.." && pwd)"
: "${V33_RUN:?V33_RUN is not set}" "${V33_DATA_CHECKOUT:?V33_DATA_CHECKOUT is not set}"
: "${V33_TYPING_PYTHON:?V33_TYPING_PYTHON is not set}" "${V33_QUPATH:?V33_QUPATH is not set}"

ki67="$V33_DATA_CHECKOUT/output/v33_registered_ki67_20261203"
: "${V33_GEOMETRY_SOURCE:?V33_GEOMETRY_SOURCE must name the sealed generation supplying geometry}"
geometry_source="$V33_GEOMETRY_SOURCE"
inventory="$ki67/typing/inventory"
outlines="$V33_RUN/cell-outlines-merge-scope"

for path in "$V33_RUN/object_call/object_calls.json" "$V33_RUN/image_edge/verification.json" \
            "$geometry_source/scientific/geometry" "$inventory"; do
  [[ -e "$path" ]] || { echo "Missing geometry-preview input: $path" >&2; exit 1; }
done
if [[ ! -d "$geometry_source/scientific/anatomy_receipts" && ! -d "$geometry_source/scientific/receipts" ]]; then
  echo "Missing geometry-preview receipts under $geometry_source/scientific (expected anatomy_receipts/ or receipts/)" >&2
  exit 1
fi
for path in "$V33_RUN/geometry-screen" "$outlines" "$V33_RUN/geometry-proposal"; do
  [[ ! -e "$path" ]] || { echo "Refusing to overwrite geometry-preview output: $path" >&2; exit 1; }
done

"$V33_TYPING_PYTHON" "$here/review_object_neighbors.py" \
  --geometry-run "$geometry_source" --out "$V33_RUN/geometry-screen"
"$V33_TYPING_PYTHON" "$here/qupath/cell_outlines.py" \
  --inventory "$inventory" --vocabulary "$repo/app/shiny_app/config/v33_cell_labels.json" \
  --geometry-run "$geometry_source" --merge-screen "$V33_RUN/geometry-screen" --out "$outlines"
"$V33_TYPING_PYTHON" "$here/preview_core_geometry.py" \
  --cell-outlines "$outlines" --source-run "$geometry_source" \
  --out "$V33_RUN/geometry-proposal" --in-run

echo "Geometry proposal is preview-only; reconcile it and integrate the accepted deltas before spatial recompute."
