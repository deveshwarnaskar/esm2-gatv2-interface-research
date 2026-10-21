#!/bin/bash
set -euo pipefail
ROOT=/mnt/d/RA_SACT_ExternalBenchmark_20261021
DIR="$ROOT/comparison"
OUT="$DIR/metalic_official_icl_chunk100"
LOG="$DIR/logs"
mkdir -p "$OUT" "$LOG"
exec 9>"$LOG/metalic_chunk100.lock"
flock -n 9 || { echo "METALIC_CHUNK100_ALREADY_RUNNING"; exit 0; }
rm -f "$LOG/metalic_chunk100.done" "$LOG/metalic_chunk100.failed"
trap 'touch "$LOG/metalic_chunk100.failed"' ERR
"$ROOT/.venv_metalic/bin/python" "$DIR/run_official_metalic_jun.py" --chunk 100 --out "$OUT"
touch "$LOG/metalic_chunk100.done"
echo "METALIC_CHUNK100_COMPLETE"
