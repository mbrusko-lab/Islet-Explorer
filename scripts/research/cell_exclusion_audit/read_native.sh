#!/usr/bin/env bash
set -euo pipefail
root=$(pwd)
out="$root/output/cell_exclusion_audit_20261202"
mkdir -p "$out/v33"
export root out
ls data/development/physical-marker-measurements/cells | sed 's/.parquet$//' | xargs -P 4 -n 5 bash -c '
  args=()
  for tag do args+=(-a "$tag"); done
  JAVA_TOOL_OPTIONS="-Xmx12g -XX:ActiveProcessorCount=4" "$HOME/QuPath/bin/QuPath" script -a "$root/data/development/qupath-review-v33-native/project.qpproj" -a "$out/v33" "${args[@]}" "$root/scripts/research/cell_exclusion_audit/read_native.groovy"
' _
