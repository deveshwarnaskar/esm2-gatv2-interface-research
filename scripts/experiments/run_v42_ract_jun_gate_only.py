#!/usr/bin/env python3
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import sys
from pathlib import Path

import numpy as np

PERMUTATIONS = 5000
BASE_SEED = 20261010
ALPHA = 0.05


def load_module(path: Path):
    spec = importlib.util.spec_from_file_location("v36_hist", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot import {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def rankdata(x: np.ndarray) -> np.ndarray:
    a = np.asarray(x)
    order = np.argsort(a, kind="mergesort")
    ranks = np.empty(len(a), dtype=np.float64)
    i = 0
    while i < len(a):
        j = i + 1
        while j < len(a) and a[order[j]] == a[order[i]]:
            j += 1
        ranks[order[i:j]] = 0.5 * ((i + 1) + j)
        i = j
    return ranks


def spearman(a: np.ndarray, b: np.ndarray) -> float:
    ra = rankdata(np.asarray(a, dtype=np.float64))
    rb = rankdata(np.asarray(b, dtype=np.float64))
    ra -= ra.mean()
    rb -= rb.mean()
    den = math.sqrt(float(np.dot(ra, ra) * np.dot(rb, rb)))
    if den <= 0:
        raise RuntimeError("undefined Spearman")
    return float(np.dot(ra, rb) / den)


def landscape_distance(Y: np.ndarray) -> np.ndarray:
    n = Y.shape[0]
    D = np.zeros((n, n), dtype=np.float64)
    for i in range(n):
        for j in range(i + 1, n):
            d = 1.0 - spearman(Y[i], Y[j])
            D[i, j] = D[j, i] = d
    return D


def upper(D: np.ndarray) -> np.ndarray:
    return np.asarray(D)[np.triu_indices(D.shape[0], 1)]


def mantel_gate(Dseq: np.ndarray, Dland: np.ndarray, fold: int) -> dict:
    x = upper(Dseq)
    y = upper(Dland)
    rho = spearman(x, y)
    rng = np.random.default_rng(BASE_SEED + int(fold))
    ge = 0
    n = Dseq.shape[0]
    for _ in range(PERMUTATIONS):
        p = rng.permutation(n)
        rp = spearman(upper(Dseq[np.ix_(p, p)]), y)
        ge += int(rp >= rho)
    p_one = (1.0 + ge) / (PERMUTATIONS + 1.0)
    eligible = bool(rho > 0.0 and p_one < ALPHA)
    return {
        "rho": rho,
        "p_one_sided": p_one,
        "permutations": PERMUTATIONS,
        "seed": BASE_SEED + int(fold),
        "eligible": eligible,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--hist-root", required=True)
    ap.add_argument("--data3", required=True)
    ap.add_argument("--partner-table", required=True)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    hist = Path(args.hist_root)
    v36 = load_module(hist / "scripts/experiments/run_v36_sact_jun.py")

    seqs, wt, targets, keys, y, nall = v36.j.load_jun_panels(args.data3, args.partner_table)
    if len(targets) != 52 or len(keys) != 294 or y.shape != (294, 52):
        raise RuntimeError(f"frozen JUN geometry changed: targets={len(targets)} keys={len(keys)} y={y.shape}")
    if any(len(seqs[t]) not in (61, 62) for t in targets):
        raise RuntimeError("frozen JUN partner sequence lengths changed")

    Y = np.asarray(y.T, dtype=np.float64)
    Dseq_all = v36.sequence_distance_matrix(targets, seqs)
    if Dseq_all.shape != (52, 52) or not np.allclose(Dseq_all, Dseq_all.T, atol=0, rtol=0):
        raise RuntimeError("invalid JUN sequence distance matrix")

    folds = {i: [] for i in range(6)}
    for idx in range(52):
        folds[idx % 6].append(idx)

    out_folds = {}
    eligible_count = 0
    for fold in range(6):
        test = set(folds[fold])
        train = np.asarray([i for i in range(52) if i not in test], dtype=int)
        Dseq = Dseq_all[np.ix_(train, train)]
        Dland = landscape_distance(Y[train])
        gate = mantel_gate(Dseq, Dland, fold)
        eligible_count += int(gate["eligible"])
        gate.update({
            "outer_train_count": int(len(train)),
            "outer_test_count": int(len(test)),
            "outer_test_targets": [targets[i] for i in folds[fold]],
        })
        out_folds[str(fold)] = gate
        print(f"fold={fold} rho={gate['rho']:.6f} p={gate['p_one_sided']:.6g} eligible={gate['eligible']}", flush=True)

    result = {
        "schema_version": 1,
        "analysis": "V42 RACT JUN source-only regime gate; no held-out outer outcomes scored",
        "protected_final_holdout_opened": False,
        "source_geometry": {
            "targets": len(targets),
            "complete_mutation_features": len(keys),
            "candidate_mutation_keys_before_complete_filter": int(nall),
            "wt_jun": wt,
        },
        "gate": {
            "distance_sequence": "normalized Levenshtein",
            "distance_landscape": "1 - Spearman(full outer-training source landscapes)",
            "statistic": "Spearman upper-triangle Mantel",
            "one_sided_alpha": ALPHA,
            "permutations": PERMUTATIONS,
            "base_seed": BASE_SEED,
        },
        "folds": out_folds,
        "sequence_eligible_folds": eligible_count,
        "jun_requirement_sequence_selected_at_least_4_of_6_still_possible": bool(eligible_count >= 4),
        "decision_if_less_than_4": (
            "V42_R1_OVERALL_FAIL_BY_PREREGISTERED_JUN_SEQUENCE_ACTIVATION_GATE"
            if eligible_count < 4 else
            "CONTINUE_TO_FROZEN_V42_OUTER_SELECTION_AND_SCORING"
        ),
    }
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "sequence_eligible_folds": eligible_count,
        "jun_sequence_activation_requirement_possible": eligible_count >= 4,
        "decision": result["decision_if_less_than_4"],
    }, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
