#!/usr/bin/env bash
# Local production-profile serving of the pubapp (fallback when HiPerGator is
# unavailable). Same profile as production: AI off, Statistics/Inflammation hidden.
# The Viewer tab is hidden locally (SHOW_VIEWER_TAB=0; no image serving).
# Usage: deploy/run-local-pubapp.sh [start|stop|status]   (env: PORT, HOST, DATA_ROOT)
set -euo pipefail
root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
port="${PORT:-7777}"
host="${HOST:-127.0.0.1}"
data_root="${DATA_ROOT:-/data/Islet-Explorer/output/v33_generation9_release_20261209/release/split/releases/v33-source-20261209-bd4db94dec53/data}"
run_dir="$root/tmp"
pidfile="$run_dir/local-pubapp.pid"
log="$run_dir/local-pubapp.log"
mkdir -p "$run_dir"

running() { [[ -f "$pidfile" ]] && kill -0 "$(cat "$pidfile")" 2>/dev/null; }

case "${1:-start}" in
  start)
    running && { echo "Already running (pid $(cat "$pidfile")) on port $port"; exit 0; }
    [[ -d "$data_root" ]] || { echo "ERROR: data root not found: $data_root" >&2; exit 1; }
    export ISLET_RUNTIME_MODE=production ISLET_DATA_SCHEMA=5 ISLET_DATA_ROOT="$data_root"
    export ISLET_ENABLE_AI=FALSE SHOW_STATISTICS_TAB=0 SHOW_INFLAMMATION_TAB=0 SHOW_VIEWER_TAB=0
    export DEBUG_CREDENTIALS=0 VIEWER_DEBUG=0
    export RETICULATE_PYTHON="${RETICULATE_PYTHON:-/home/smith6jt/miniconda3/envs/scvi-env/bin/python}"
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
    cd "$root/pubapp"
    setsid nohup Rscript -e "shiny::runApp('.', host='$host', port=$port, launch.browser=FALSE)" \
      >"$log" 2>&1 </dev/null &
    echo $! >"$pidfile"
    echo "Started pid $! ; http://$host:$port ; log: $log"
    ;;
  stop)
    running && kill "$(cat "$pidfile")" && echo stopped || echo "not running"
    rm -f "$pidfile"
    ;;
  status)
    running && echo "running (pid $(cat "$pidfile")) on $host:$port" || echo "not running"
    ;;
  *) echo "usage: $0 [start|stop|status]" >&2; exit 64 ;;
esac
