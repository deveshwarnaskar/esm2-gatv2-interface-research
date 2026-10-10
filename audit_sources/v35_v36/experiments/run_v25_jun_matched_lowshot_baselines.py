#!/usr/bin/env python3
from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
V24 = HERE / "run_v24_jun_llrc_independent_replication.py"
spec = importlib.util.spec_from_file_location("v24_rep", V24)
v = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v)
j = v.j

SEED = v.SEED
BOOT = v.BOOT
ANCHORS = v.ANCHORS
V24_EXPECTED = 0.6159364592971084
CONS_EXPECTED = 0.6127009801504468
DELTA_EXPECTED = 0.0032354791466615595
WINS_EXPECTED = 33

SIMPLE_CANDIDATES = [("CONSENSUS", 0.0)]
SIMPLE_CANDIDATES += [("NEAREST", 1.0)]
SIMPLE_CANDIDATES += [("KNN", float(k)) for k in (2, 3, 5, 10)]
SIMPLE_CANDIDATES += [("SOFTMAX", float(t)) for t in (0.1, 1.0, 10.0, 100.0)]
SIMPLE_CANDIDATES += [("FULL_RIDGE", float(lam)) for lam in (0.01, 0.1, 1.0, 10.0, 100.0)]


def simple_context(Y: np.ndarray, src_idx):
    src = np.asarray(list(map(int, src_idx)), dtype=int)
    mu = Y[src].mean(axis=0)
    residual = Y[src] - mu[None, :]
    var = residual.var(axis=0)
    order = np.lexsort((np.arange(Y.shape[1]), -var))
    anchors = tuple(map(int, order[:ANCHORS]))
    eval_idx = np.asarray([q for q in range(Y.shape[1]) if q not in set(anchors)], dtype=int)
    return {"src": src, "mu": mu, "residual": residual, "anchors": anchors, "eval_idx": eval_idx}


def _center(x):
    x = np.asarray(x, dtype=np.float64)
    return x - x.mean()


def calibration_mse(Y: np.ndarray, held_vec: np.ndarray, ctx):
    a = np.asarray(ctx["anchors"], dtype=int)
    target = _center(held_vec[a])
    vals = []
    for t in ctx["src"]:
        vals.append(float(np.mean((_center(Y[t, a]) - target) ** 2)))
    return np.asarray(vals, dtype=np.float64)


def predict_simple(candidate, Y: np.ndarray, held_vec: np.ndarray, ctx):
    kind, param = candidate
    mu = np.asarray(ctx["mu"], dtype=np.float64)
    if kind == "CONSENSUS":
        return mu
    d = calibration_mse(Y, held_vec, ctx)
    src = ctx["src"]
    if kind == "NEAREST":
        return np.asarray(Y[int(src[int(np.argmin(d))])], dtype=np.float64)
    if kind == "KNN":
        k = min(int(param), len(src))
        idx = np.argsort(d, kind="mergesort")[:k]
        return np.asarray(Y[src[idx]].mean(axis=0), dtype=np.float64)
    if kind == "SOFTMAX":
        z = -float(param) * d
        z = z - z.max()
        w = np.exp(z)
        w = w / w.sum()
        return np.asarray(w @ Y[src], dtype=np.float64)
    if kind == "FULL_RIDGE":
        a = np.asarray(ctx["anchors"], dtype=int)
        R = np.asarray(ctx["residual"], dtype=np.float64)
        X = R[:, a].T  # [12, nsrc]
        target = np.asarray(held_vec[a], dtype=np.float64) - mu[a]
        lam = float(param)
        # Primal/dual ridge identity; dual solve is only 12x12.
        dual = np.linalg.solve(X @ X.T + lam * np.eye(len(a)), target)
        w = X.T @ dual
        return mu + w @ R
    raise ValueError(candidate)


def inner_score_simple(candidate, outer_train_idx, Y):
    vals = []
    train = list(map(int, outer_train_idx))
    for held in train:
        src = [t for t in train if t != held]
        ctx = simple_context(Y, src)
        pred = predict_simple(candidate, Y, Y[held], ctx)
        vals.append(v.spearman(Y[held, ctx["eval_idx"]], pred[ctx["eval_idx"]]))
    return float(np.mean(vals))


def choose_simple(train_idx, Y):
    scored = [(inner_score_simple(c, train_idx, Y), order, c)
              for order, c in enumerate(SIMPLE_CANDIDATES)]
    scored.sort(key=lambda x: (-x[0], x[1]))
    return scored[0][2], [
        {"kind": c[0], "parameter": c[1], "inner_macro_spearman": score}
        for score, _, c in scored
    ]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data3", required=True)
    ap.add_argument("--partner-table", required=True)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    _, wt, targets, keys, y, nall = j.load_jun_panels(args.data3, args.partner_table)
    if len(targets) != 52 or len(keys) != 294 or y.shape != (294, 52):
        raise RuntimeError(f"frozen JUN counts changed: {len(targets)}, {len(keys)}, {y.shape}")
    Y = np.asarray(y.T, dtype=np.float64)

    folds = {i: [] for i in range(6)}
    for idx in range(52):
        folds[idx % 6].append(idx)

    names = ("LLRC", "SIMPLE_SELECTOR", "CONSENSUS")
    qs = ("spearman", "centered_rmse", "top10_overlap")
    M = {name: {q: np.full(52, np.nan, dtype=float) for q in qs} for name in names}
    llrc_selection, simple_selection = {}, {}
    anchor_counts = np.zeros(52, dtype=int)
    overlaps = np.zeros(52, dtype=bool)

    for fold in range(6):
        test_idx = np.asarray(folds[fold], dtype=int)
        train_idx = np.asarray([i for i in range(52) if i not in set(test_idx)], dtype=int)

        llrc_choice, llrc_rank = v.choose_candidate(train_idx, Y)
        simple_choice, simple_rank = choose_simple(train_idx, Y)
        ctx_llrc = v.build_context(Y, train_idx)
        ctx_simple = simple_context(Y, train_idx)
        if ctx_llrc["anchors"] != ctx_simple["anchors"]:
            raise RuntimeError("LLRC/simple anchor mismatch")
        if not np.array_equal(ctx_llrc["eval_idx"], ctx_simple["eval_idx"]):
            raise RuntimeError("LLRC/simple eval mismatch")

        llrc_selection[str(fold)] = {
            "chosen": {"kind": llrc_choice[0], "rank": llrc_choice[1], "lambda": llrc_choice[2]},
            "inner_ranking": llrc_rank,
        }
        simple_selection[str(fold)] = {
            "chosen": {"kind": simple_choice[0], "parameter": simple_choice[1]},
            "inner_ranking": simple_rank,
        }
        print(f"fold {fold} llrc={llrc_choice} simple={simple_choice}", flush=True)

        for t in test_idx:
            anchor_counts[t] = len(ctx_llrc["anchors"])
            overlaps[t] = bool(set(ctx_llrc["anchors"]) & set(ctx_llrc["eval_idx"].tolist()))
            pllrc = v.predict(llrc_choice, ctx_llrc, Y[t])
            psimple = predict_simple(simple_choice, Y, Y[t], ctx_simple)
            pcons = np.asarray(ctx_llrc["mu"], dtype=float)
            obs = Y[t, ctx_llrc["eval_idx"]]
            for name, pred in (("LLRC", pllrc), ("SIMPLE_SELECTOR", psimple), ("CONSENSUS", pcons)):
                mm = v.metrics(obs, pred[ctx_llrc["eval_idx"]])
                for q, value in mm.items():
                    M[name][q][t] = value

    for name in names:
        for q in qs:
            if not np.isfinite(M[name][q]).all():
                raise RuntimeError(f"incomplete {name}/{q}")

    macro = {name: {q: float(M[name][q].mean()) for q in qs} for name in names}
    per_target = {
        name: {targets[t]: {q: float(M[name][q][t]) for q in qs} for t in range(52)}
        for name in names
    }
    sp = {name: M[name]["spearman"] for name in names}
    boot = {
        "LLRC": v.bootstrap(sp["LLRC"]),
        "SIMPLE_SELECTOR": v.bootstrap(sp["SIMPLE_SELECTOR"]),
        "LLRC_minus_SIMPLE_SELECTOR": v.bootstrap(sp["LLRC"] - sp["SIMPLE_SELECTOR"]),
        "LLRC_minus_CONSENSUS": v.bootstrap(sp["LLRC"] - sp["CONSENSUS"]),
    }
    wins_simple = int(np.sum(sp["LLRC"] > sp["SIMPLE_SELECTOR"]))
    wins_cons = int(np.sum(sp["LLRC"] > sp["CONSENSUS"]))

    reproduction = {
        "llrc_macro": abs(macro["LLRC"]["spearman"] - V24_EXPECTED) < 1e-12,
        "consensus_macro": abs(macro["CONSENSUS"]["spearman"] - CONS_EXPECTED) < 1e-12,
        "llrc_consensus_delta_mean": abs(boot["LLRC_minus_CONSENSUS"]["mean"] - DELTA_EXPECTED) < 1e-12,
        "llrc_consensus_wins": wins_cons == WINS_EXPECTED,
    }
    if not all(reproduction.values()):
        raise RuntimeError(f"V24 reproduction failed: {reproduction}")

    checks = {
        "V24_reproduction_invariants": all(reproduction.values()),
        "LLRC_minus_SIMPLE_SELECTOR_bootstrap_lower_above_zero": boot["LLRC_minus_SIMPLE_SELECTOR"]["ci95"][0] > 0,
        "LLRC_beats_SIMPLE_SELECTOR_at_least_31_of_52_targets": wins_simple >= 31,
        "LLRC_positive_bootstrap": boot["LLRC"]["ci95"][0] > 0,
        "source_integrity_counts": len(targets) == 52 and len(keys) == 294,
        "exactly_12_calibration_mutations_per_target": bool(np.all(anchor_counts == ANCHORS)),
        "zero_calibration_evaluation_overlap": not bool(np.any(overlaps)),
        "protected_holdout_sealed": True,
    }
    passed = all(checks.values())
    result = {
        "schema_version": 1,
        "status": "V25_LLRC_MATCHED_BASELINE_SUPERIOR" if passed else "V25_LLRC_NOT_JUSTIFIED_OVER_MATCHED_SIMPLE_BASELINE",
        "candidate": "V25 JUN matched low-shot baseline challenge",
        "novelty_claim": "NONE",
        "protected_holdout_opened": False,
        "source": {"targets": len(targets), "complete_mutation_features": len(keys), "candidate_mutation_keys_before_complete_filter": int(nall), "wt_jun": wt},
        "calibration_mutations_per_target": ANCHORS,
        "evaluation_mutations_per_target": 294 - ANCHORS,
        "llrc_selection": llrc_selection,
        "simple_selection": simple_selection,
        "simple_candidate_family": [{"kind": c[0], "parameter": c[1]} for c in SIMPLE_CANDIDATES],
        "macro": macro,
        "per_target": per_target,
        "bootstrap": boot,
        "targets_LLRC_beats_SIMPLE_SELECTOR": wins_simple,
        "targets_LLRC_beats_CONSENSUS": wins_cons,
        "reproduction": reproduction,
        "checks": checks,
        "passed": passed,
        "decision": "LLRC is justified over matched simple low-shot baselines" if passed else "prefer the matched simple baseline under this access regime unless a new independent test reverses this result",
    }
    path = Path(args.output)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": result["status"], "macro": macro, "bootstrap": boot,
        "wins_simple": wins_simple, "wins_consensus": wins_cons,
        "simple_selection": {k: x["chosen"] for k, x in simple_selection.items()},
        "llrc_selection": {k: x["chosen"] for k, x in llrc_selection.items()},
        "checks": checks,
    }, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
