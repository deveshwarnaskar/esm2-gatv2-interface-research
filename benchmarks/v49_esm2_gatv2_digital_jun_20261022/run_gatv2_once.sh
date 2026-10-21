#!/bin/bash
set -uo pipefail
root=/mnt/d/RA_SACT_ExternalBenchmark_20261021
repo="$root/github_digital_graph_v49_20261022"
target="$repo/benchmarks/v49_esm2_gatv2_digital_jun_20261022"
exec 9>"$target/run.lock"
flock -n 9 || { echo 'A RUN IS ALREADY ACTIVE'; exit 40; }
export OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
"$root/.venv_metalic/bin/python" -u "$target/evaluate_mutation_gatv2.py" \
 --repo "$repo" \
 --workbook "$root/public_inputs/jun_data3.xlsx" \
 --out "$target/result.json"
echo EXIT_CODE:$?
