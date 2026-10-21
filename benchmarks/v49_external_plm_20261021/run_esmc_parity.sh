#!/usr/bin/env bash
set -euo pipefail
ROOT=/mnt/d/RA_SACT_ExternalBenchmark_20261021
OUT="$ROOT/comparison"; LOG="$OUT/logs"
mkdir -p "$OUT/esmc-300m-torch211"
rm -f "$LOG/esmc_parity.done" "$LOG/esmc_parity.failed"
trap 'touch "$LOG/esmc_parity.failed"' ERR
export HF_HOME="$ROOT/hf_model_cache"
export HF_HUB_DISABLE_TELEMETRY=1
export OMP_NUM_THREADS=3
"$ROOT/.venv_plm/bin/python" "$OUT/score_plm_zero_shot.py" --model esmc-300m --input-dir "$OUT" --out-dir "$OUT/esmc-300m-torch211"
"$ROOT/.venv/bin/python" "$OUT/evaluate_zero_shot.py" --repo "$ROOT/source_v49" \
--workbook "$ROOT/public_inputs/jun_data3.xlsx" --replay "$OUT/jun_frozen_5000.json" \
--scores "$OUT/esmc-300m-torch211/esmc-300m_zero_shot.csv" \
--provenance "$OUT/esmc-300m-torch211/esmc-300m_provenance.json" \
--out "$OUT/esmc-300m-torch211/esmc-300m_vs_v49.json"
"$ROOT/.venv/bin/python" "$OUT/evaluate_lm_assisted.py" --repo "$ROOT/source_v49" \
--workbook "$ROOT/public_inputs/jun_data3.xlsx" --replay "$OUT/jun_frozen_5000.json" \
--lm-scores "$OUT/esmc-300m-torch211/esmc-300m_zero_shot.csv" \
--lm-provenance "$OUT/esmc-300m-torch211/esmc-300m_provenance.json" \
--out "$OUT/esmc-300m-torch211/esmc-300m_assisted_vs_v49.json"
"$ROOT/.venv/bin/python" "$OUT/compare_esmc_parity.py"
touch "$LOG/esmc_parity.done"
