"""Score-blind exact binder-sequence overlap of official 5A12 score tables."""

from __future__ import annotations

import csv
import hashlib
import io
import json
import urllib.request
from pathlib import Path


REF = "7d9c73e23c3c535fbb73ef073cf2fb9633e1fda8"
BASE = f"https://raw.githubusercontent.com/MSBMI-SAFE/AbBiBench/{REF}/notebooks/scoring_outputs/"


def inventory(target: str) -> tuple[dict, set[tuple[str, str]]]:
    name = f"5a12_{target}_benchmarking_data_ProteinMPNN_scores.csv"
    with urllib.request.urlopen(BASE + name, timeout=180) as stream:
        raw = stream.read(20_000_001)
    if len(raw) > 20_000_000:
        raise ValueError("score table exceeds 20 MB bounded download")
    reader = csv.DictReader(io.StringIO(raw.decode("utf-8-sig")))
    if not {"heavy_chain_seq", "light_chain_seq", "binding_score", "log-likelihood"} <= set(reader.fieldnames or []):
        raise ValueError("source schema changed")
    pairs = set()
    rows = 0
    duplicates = 0
    for row in reader:
        rows += 1
        key = (row["heavy_chain_seq"], row["light_chain_seq"])
        if key in pairs:
            duplicates += 1
        pairs.add(key)
    return {
        "file": name, "file_sha256": hashlib.sha256(raw).hexdigest(),
        "file_bytes": len(raw), "rows": rows, "distinct_sequences": len(pairs),
        "duplicate_sequence_rows": duplicates,
    }, pairs


def main() -> None:
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    ang2, a = inventory("ang2")
    vegf, v = inventory("vegf")
    both = sorted(a & v)
    digest = hashlib.sha256("\n".join("|".join(x) for x in both).encode()).hexdigest()
    out = {
        "protocol": "ABBIBENCH_5A12_PAIR_INVENTORY_FREEZE_20261007",
        "source_revision": REF, "ang2": ang2, "vegf": vegf,
        "exact_shared_heavy_light_sequences": len(both),
        "shared_sequence_list_sha256": digest,
        "shared_sequence_key_sha256": [hashlib.sha256("|".join(x).encode()).hexdigest() for x in both],
        "binding_scores_or_model_likelihoods_analyzed": False,
        "interpretation": "Metadata overlap only; one antibody family, differing assay scales and pretrained score semantics unverified.",
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
