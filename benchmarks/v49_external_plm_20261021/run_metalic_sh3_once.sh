#!/usr/bin/env bash
set -euo pipefail
ROOT=/mnt/d/RA_SACT_ExternalBenchmark_20261021
DIR="$ROOT/comparison"
LOG="$DIR/logs"
mkdir -p "$LOG" "$DIR/metalic_sh3_icl_chunk100"
exec 9>"$LOG/metalic_sh3.lock"
if ! flock -n 9; then
  echo "Already running; exiting duplicate invocation"
  exit 0
fi
rm -f "$LOG/metalic_sh3.done" "$LOG/metalic_sh3.failed"
trap 'touch "$LOG/metalic_sh3.failed"' ERR
export PYTHONUNBUFFERED=1
export OMP_NUM_THREADS=3
"$ROOT/.venv_metalic/bin/python" "$DIR/run_official_metalic_sh3.py" --chunk 100 --out "$DIR/metalic_sh3_icl_chunk100"
touch "$LOG/metalic_sh3.done"
echo "METALIC_SH3_COMPLETE"
