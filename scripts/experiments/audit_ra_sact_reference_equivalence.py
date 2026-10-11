#!/usr/bin/env python3
"""Audit the packaged RA-SACT operators against archived JUN implementations.

This is a reproduction/packaging audit only. It performs no architecture
search, changes no grid or threshold, and never reads the protected holdout.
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


v36 = load_module("v36_reference_equiv", HERE / "run_v36_sact_jun.py")
centering_audit = load_module(
    "v49_centering_audit_reference_equiv", HERE / "audit_v49_jun_centering_consistency.py"
)
ref = load_module("ra_sact_reference_module", ROOT / "src/interface_esm/ra_sact.py")


def matrix_sha256(rows: list[np.ndarray]) -> str:
    arr = np.asarray(rows, dtype=np.float64)
    return hashlib.sha256(arr.tobytes(order="C")).hexdigest()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--jun-data3", type=Path, required=True)
    ap.add_argument("--jun-partner-table", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()

    seqs, wt, targets, keys, y, nall = v36.j.load_jun_panels(
        str(args.jun_data3), str(args.jun_partner_table)
    )
    if len(targets) != 52 or len(keys) != 294 or y.shape != (294, 52):
        raise RuntimeError("frozen JUN geometry changed")
    Y = np.asarray(y.T, dtype=np.float64)
    seqdist = v36.sequence_distance_matrix(targets, seqs)

    folds = {i: [] for i in range(6)}
    for idx in range(52):
        folds[idx % 6].append(idx)

    hist_old: list[np.ndarray] = [None] * 52  # type: ignore[list-item]
    hist_new: list[np.ndarray] = [None] * 52  # type: ignore[list-item]
    canon_old: list[np.ndarray] = [None] * 52  # type: ignore[list-item]
    canon_new: list[np.ndarray] = [None] * 52  # type: ignore[list-item]
    fold_records: dict[str, dict] = {}

    for fold in range(6):
        test_idx = np.asarray(folds[fold], dtype=int)
        train_idx = np.asarray([i for i in range(52) if i not in set(test_idx)], dtype=int)
        hist_choice, _ = v36.choose_sact(train_idx, Y, seqdist)
        canon_choice, _ = centering_audit.choose_centered_sact(train_idx, Y, seqdist)
        ctx = v36.v25.simple_context(Y, train_idx)
        anchors = np.asarray(ctx["anchors"], dtype=int)
        if not np.array_equal(np.asarray(ctx["src"], dtype=int), train_idx):
            raise RuntimeError("unexpected JUN source ordering")

        fold_records[str(fold)] = {
            "historical_choice": {"scale": float(hist_choice[0]), "beta": float(hist_choice[1])},
            "canonical_centered_choice": {"scale": float(canon_choice[0]), "beta": float(canon_choice[1])},
            "anchors": anchors.tolist(),
        }

        for t in test_idx:
            old_hist = v36.predict_sact(hist_choice, Y, int(t), ctx, seqdist)
            new_hist = ref.predict_sact(
                Y[train_idx],
                Y[int(t), anchors],
                anchors,
                seqdist[int(t), train_idx],
                ref.SACTCandidate(float(hist_choice[0]), float(hist_choice[1])),
                mode=ref.SACTMode.HISTORICAL_JUN_RAW_DIVISOR,
            )
            if not np.array_equal(old_hist, new_hist):
                raise RuntimeError(f"historical JUN reference mismatch at target {int(t)}")

            old_canon = centering_audit.centered_predict_sact(
                canon_choice, Y, int(t), ctx, seqdist
            )
            new_canon = ref.predict_sact(
                Y[train_idx],
                Y[int(t), anchors],
                anchors,
                seqdist[int(t), train_idx],
                ref.SACTCandidate(float(canon_choice[0]), float(canon_choice[1])),
                mode=ref.SACTMode.CANONICAL_CENTERED_DIVISOR,
            )
            if not np.array_equal(old_canon, new_canon):
                raise RuntimeError(f"canonical centered reference mismatch at target {int(t)}")

            hist_old[int(t)] = old_hist
            hist_new[int(t)] = new_hist
            canon_old[int(t)] = old_canon
            canon_new[int(t)] = new_canon

    if any(x is None for x in hist_old + hist_new + canon_old + canon_new):
        raise RuntimeError("incomplete equivalence coverage")

    h_old = matrix_sha256(hist_old)
    h_new = matrix_sha256(hist_new)
    c_old = matrix_sha256(canon_old)
    c_new = matrix_sha256(canon_new)
    if h_old != h_new or c_old != c_new:
        raise RuntimeError("prediction matrix digest mismatch")

    result = {
        "schema_version": 1,
        "status": "RA_SACT_REFERENCE_EQUIVALENCE_PASS",
        "audit_kind": "packaging/reference equivalence; not architecture search",
        "protected_holdout_opened": False,
        "posthoc_tuning": False,
        "architecture_changed": False,
        "jun": {
            "targets": 52,
            "features": 294,
            "candidate_mutation_keys_before_complete_filter": int(nall),
            "historical_jun_byte_equal_targets": 52,
            "canonical_centered_byte_equal_targets": 52,
            "historical_prediction_matrix_sha256": h_new,
            "canonical_centered_prediction_matrix_sha256": c_new,
            "folds": fold_records,
        },
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
