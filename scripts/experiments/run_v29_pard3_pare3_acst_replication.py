#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import math
import re
import subprocess
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BASE_PATH = HERE / "run_v28_kras_acst_replication.py"
spec = importlib.util.spec_from_file_location("v28base", BASE_PATH)
v = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v)

SOURCE_COMMIT = "4a03f7a105a2606e812dd8a4fa88272519ddab86"
CONTEXTS = (
    "A16K", "A80K", "A80L", "A80R", "D60I", "E26R", "E61A", "E61Q", "E61R",
    "E79H", "E79K", "E79R", "F73A", "F73K", "F73L", "G62A", "G62D", "G62L",
    "G62Y", "G66A", "G66D", "I33V", "K44R", "K63D", "K63L", "R77F", "R77L",
    "R81A", "R81D", "V17F", "V71F", "W41L", "W59A", "W59L", "W59T", "W59V",
)
EXPECTED_CONTEXTS = 36
EXPECTED_COMMON_CANONICAL = 1931
EXPECTED_POSITIONS = 102
CALIBRATION_BUDGET = 19
EXPECTED_EVALUATION = 1912
CANONICAL_RE = re.compile(r"^[ACDEFGHIKLMNPQRSTVWY][0-9]+[ACDEFGHIKLMNPQRSTVWY]$")


def source_head(repo: Path) -> str:
    return subprocess.check_output(["git", "-C", str(repo), "rev-parse", "HEAD"], text=True).strip()


def load_matrix(repo: Path):
    if source_head(repo) != SOURCE_COMMIT:
        raise RuntimeError(f"source commit mismatch: {source_head(repo)}")
    root = repo / "data/2bayesian_inference_output/toxin_singles_in_at_bgs/high_antitoxin"
    maps: dict[str, dict[str, float]] = {}
    for context in CONTEXTS:
        path = root / f"t_singles_in_at_bg_{context}_high_expression.csv"
        if not path.exists():
            raise RuntimeError(f"missing source file: {path}")
        m: dict[str, float] = {}
        with path.open(newline="") as f:
            for row in csv.DictReader(f):
                key = row["aa_mut"]
                try:
                    value = float(row["mean_fit"])
                except (TypeError, ValueError):
                    continue
                if not math.isfinite(value):
                    continue
                if key in m:
                    raise RuntimeError(f"duplicate mutation {key} in {context}")
                m[key] = value
        maps[context] = m

    if len(maps) != EXPECTED_CONTEXTS:
        raise RuntimeError("context count changed")
    common = set.intersection(*(set(maps[c]) for c in CONTEXTS))
    keys = sorted(
        k for k in common
        if CANONICAL_RE.fullmatch(k) and k[0] != k[-1]
    )
    if len(keys) != EXPECTED_COMMON_CANONICAL:
        raise RuntimeError(f"canonical common count changed: {len(keys)}")
    positions = {int(k[1:-1]) for k in keys}
    if len(positions) != EXPECTED_POSITIONS:
        raise RuntimeError(f"position count changed: {len(positions)}")
    y = np.asarray([[maps[c][k] for k in keys] for c in CONTEXTS], dtype=np.float64)
    if y.shape != (EXPECTED_CONTEXTS, EXPECTED_COMMON_CANONICAL) or not np.isfinite(y).all():
        raise RuntimeError("invalid source matrix")
    return keys, y


def key_json(key: str):
    return {"wt": key[0], "position_1based": int(key[1:-1]), "mut": key[-1], "source_id": key}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--source-repo", required=True)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    repo = Path(args.source_repo)
    keys, y = load_matrix(repo)
    acst_s, consensus_s = [], []
    acst_r, consensus_r = [], []
    acst_t, consensus_t = [], []
    folds = {}

    for held in range(EXPECTED_CONTEXTS):
        train_idx = [i for i in range(EXPECTED_CONTEXTS) if i != held]
        source = y[train_idx]
        target = y[held]
        expert, inner_ranking = v.choose_expert(source)
        calibration = v.variance_probes(source, CALIBRATION_BUDGET)
        evaluation = v.complement(EXPECTED_COMMON_CANONICAL, calibration)
        if len(calibration) != CALIBRATION_BUDGET or len(evaluation) != EXPECTED_EVALUATION:
            raise RuntimeError("access-size invariant failed")
        if set(calibration.tolist()) & set(evaluation.tolist()):
            raise RuntimeError("calibration/evaluation overlap")

        pred_acst = v.predict_profile(source, target[calibration], calibration, expert)
        pred_consensus = source.mean(axis=0)
        sa = v.spearman(target[evaluation], pred_acst[evaluation])
        sc = v.spearman(target[evaluation], pred_consensus[evaluation])
        ra = v.centered_rmse(target[evaluation], pred_acst[evaluation])
        rc = v.centered_rmse(target[evaluation], pred_consensus[evaluation])
        ta = v.topk_overlap(target[evaluation], pred_acst[evaluation], 50)
        tc = v.topk_overlap(target[evaluation], pred_consensus[evaluation], 50)
        acst_s.append(sa); consensus_s.append(sc)
        acst_r.append(ra); consensus_r.append(rc)
        acst_t.append(ta); consensus_t.append(tc)
        folds[CONTEXTS[held]] = {
            "chosen": {"kind": expert.kind, "parameter": expert.parameter},
            "inner_ranking": inner_ranking,
            "n_calibration": CALIBRATION_BUDGET,
            "n_evaluation": EXPECTED_EVALUATION,
            "calibration_mutations": [key_json(keys[i]) for i in calibration],
            "ACST": {"spearman": sa, "centered_rmse": ra, "top50_overlap": ta},
            "CONSENSUS": {"spearman": sc, "centered_rmse": rc, "top50_overlap": tc},
        }

    a = np.asarray(acst_s, dtype=np.float64)
    c = np.asarray(consensus_s, dtype=np.float64)
    d = a - c
    rng = np.random.default_rng(v.SEED)
    ba = v.bootstrap(a, rng)
    bc = v.bootstrap(c, rng)
    bd = v.bootstrap(d, rng)
    for b in (ba, bc, bd): b["unit"] = "held_out_background"
    wins = int(np.sum(a > c))
    passed = bool(ba["ci95"][0] > 0 and bd["ci95"][0] > 0 and wins >= 22)

    out = {
        "schema_version": 1,
        "analysis": "V29 ParE3/ParD3 ACST independent replication",
        "status": "V29_PARDE3_ACST_REPLICATION_PASS" if passed else "V29_PARDE3_ACST_REPLICATION_FAIL",
        "passed": passed,
        "novelty_claim": "NONE",
        "protected_holdout_opened": False,
        "source": {
            "repository": "ddingding/coevolution_mechanism",
            "commit": SOURCE_COMMIT,
            "subdir": "data/2bayesian_inference_output/toxin_singles_in_at_bgs/high_antitoxin",
            "value_column": "mean_fit",
            "semantic": "mean posterior growth rate relative to the antitoxin single mutant in that sample",
        },
        "cohort": {
            "contexts": list(CONTEXTS),
            "n_contexts": EXPECTED_CONTEXTS,
            "n_common_canonical_substitutions": EXPECTED_COMMON_CANONICAL,
            "n_positions": EXPECTED_POSITIONS,
            "calibration_per_context": CALIBRATION_BUDGET,
            "evaluation_per_context": EXPECTED_EVALUATION,
        },
        "macro": {
            "ACST": {"spearman": float(a.mean()), "centered_rmse": float(np.mean(acst_r)), "top50_overlap": float(np.mean(acst_t))},
            "CONSENSUS": {"spearman": float(c.mean()), "centered_rmse": float(np.mean(consensus_r)), "top50_overlap": float(np.mean(consensus_t))},
            "ACST_minus_CONSENSUS_spearman": float(d.mean()),
        },
        "bootstrap": {"ACST": ba, "CONSENSUS": bc, "ACST_minus_CONSENSUS": bd},
        "contexts_ACST_beats_CONSENSUS": wins,
        "criteria": {
            "ACST_positive_lower_gt_0": bool(ba["ci95"][0] > 0),
            "ACST_minus_CONSENSUS_lower_gt_0": bool(bd["ci95"][0] > 0),
            "ACST_beats_consensus_at_least_22_of_36": bool(wins >= 22),
            "exactly_19_calibration_each": True,
            "exactly_1912_evaluation_each": True,
            "zero_calibration_evaluation_overlap": True,
            "source_and_cohort_invariants": True,
            "protected_holdout_sealed": True,
        },
        "folds": folds,
    }
    dest = Path(args.output)
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "status": out["status"],
        "macro": out["macro"],
        "bootstrap": out["bootstrap"],
        "wins": wins,
        "chosen": {k: x["chosen"] for k, x in folds.items()},
    }, sort_keys=True))


if __name__ == "__main__":
    main()
