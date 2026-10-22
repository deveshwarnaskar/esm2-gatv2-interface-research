#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONPATH="src${PYTHONPATH:+:$PYTHONPATH}"
AUDIT_PYTHON="${AUDIT_PYTHON:-python}"
if [ ! -f results/oriented_gatv2_source_only_manifest_20261022.json ]; then
 "$AUDIT_PYTHON" scripts/freeze_oriented_gatv2_source_split.py
fi
if [ ! -f results/oriented_gatv2_qualified_source_manifest_20261022.json ]; then
 "$AUDIT_PYTHON" scripts/qualify_oriented_gatv2_source.py
fi
"$AUDIT_PYTHON" scripts/verify_oriented_training_forward.py
"$AUDIT_PYTHON" scripts/train_oriented_gatv2_source_only.py --repo .
"$AUDIT_PYTHON" scripts/summarize_oriented_gatv2_source.py
