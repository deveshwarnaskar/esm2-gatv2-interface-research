#!/usr/bin/env python3
"""Byte-equivalence audit for packaged historical SH3/V37 SACT mode.

This is a packaging/reproduction audit only. It reuses the archived V37 fold
construction, candidate grid, source selection, calibration geometry, target
sequences, and selected outer-fold candidates. It never changes scientific
choices or reads the protected project holdout.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


v37 = load_module("v37_sh3_reference_equiv", HERE / "run_v37_sact_sh3_replication.py")
ref = load_module("ra_sact_reference_sh3", ROOT / "src/interface_esm/ra_sact.py")


def matrix_sha256(rows: list[np.ndarray]) -> str:
    arr = np.asarray(rows, dtype=np.float64)
    return hashlib.sha256(arr.tobytes(order="C")).hexdigest()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dms-dir", type=Path, required=True)
    ap.add_argument("--target-tsv", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()

    m = v37.m
    v26 = v37.v26

    wt, y, row_counts = m.load_native_myo3_panels(str(args.dms_dir))
    expected_wt = "PKFEAAYDFPGSGSSSELPLKKGDIVFISRDEPSGWSLAKLLDGSKEGWVPTAYMTPYK"
    if wt != expected_wt:
        raise RuntimeError(f"unexpected frozen Myo3 WT: {wt}")

    seqs = m.load_targets(str(args.target_tsv))
    if list(seqs) != m.TARGETS:
        raise RuntimeError("target sequence order mismatch")

    yflat, site_to_flat = v26.flatten_y(y, wt)
    seqdist = v37.sequence_distance_matrix(m.TARGETS, seqs)
    if yflat.shape != (8, 58 * 19):
        raise RuntimeError(f"unexpected flattened SH3 geometry: {yflat.shape}")

    archived: list[np.ndarray | None] = [None] * 8
    packaged: list[np.ndarray | None] = [None] * 8
    fold_records: dict[str, dict] = {}

    for fold in range(4):
        test_names = m.FOLDS[fold]
        test_idx = np.asarray([m.TARGETS.index(t) for t in test_names], dtype=int)
        train_idx = np.asarray([i for i in range(8) if i not in set(test_idx)], dtype=int)

        choice, ranking = v37.choose_sact(
            v37.CANDIDATES, train_idx, yflat, site_to_flat, seqdist
        )
        ctx = v26.build_simple_context(yflat, train_idx, site_to_flat)
        if len(ctx["cal_flat"]) != 19 or len(ctx["eval_sites"]) != 52:
            raise RuntimeError("frozen SH3 calibration/evaluation geometry changed")
        if not np.array_equal(np.asarray(ctx["src"], dtype=int), train_idx):
            raise RuntimeError("unexpected SH3 source ordering")

        fold_records[str(fold)] = {
            "test_targets": list(test_names),
            "chosen": {"scale": float(choice[0]), "beta": float(choice[1])},
            "anchors_1_based": [int(p + 1) for p in ctx["anchors"]],
            "best_inner_macro_spearman": float(ranking[0]["inner_macro_spearman"]),
        }

        cal_flat = np.asarray(ctx["cal_flat"], dtype=int)
        for t in test_idx:
            old = np.asarray(v37.predict_sact(choice, yflat, int(t), ctx, seqdist), dtype=np.float64)
            new = ref.predict_sact(
                yflat[train_idx],
                yflat[int(t), cal_flat],
                cal_flat,
                seqdist[int(t), train_idx],
                ref.SACTCandidate(float(choice[0]), float(choice[1])),
                mode=ref.SACTMode.HISTORICAL_SH3_CENTERED_MULTIPLIER,
            )
            if not np.array_equal(old, new):
                diff = float(np.max(np.abs(old - new)))
                raise RuntimeError(
                    f"historical SH3 packaged-reference mismatch at target "
                    f"{m.TARGETS[int(t)]}: max_abs={diff}"
                )
            archived[int(t)] = old
            packaged[int(t)] = new

    if any(x is None for x in archived + packaged):
        raise RuntimeError("incomplete SH3 equivalence coverage")

    archived_rows = [np.asarray(x, dtype=np.float64) for x in archived]
    packaged_rows = [np.asarray(x, dtype=np.float64) for x in packaged]
    old_digest = matrix_sha256(archived_rows)
    new_digest = matrix_sha256(packaged_rows)
    if old_digest != new_digest:
        raise RuntimeError("SH3 prediction-matrix digest mismatch")

    result = {
        "schema_version": 1,
        "status": "RA_SACT_SH3_REFERENCE_EQUIVALENCE_PASS",
        "audit_kind": "packaging/reference equivalence; not architecture search",
        "architecture_changed": False,
        "posthoc_tuning": False,
        "protected_holdout_opened": False,
        "sh3": {
            "targets": 8,
            "features": int(yflat.shape[1]),
            "historical_sh3_byte_equal_targets": 8,
            "historical_sh3_prediction_matrix_sha256": new_digest,
            "row_counts": {str(k): int(v) for k, v in row_counts.items()},
            "folds": fold_records,
        },
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
