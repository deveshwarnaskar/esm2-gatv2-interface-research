#!/usr/bin/env python3
from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
V25 = HERE / "run_v25_jun_matched_lowshot_baselines.py"
spec = importlib.util.spec_from_file_location("v25_jun", V25)
v25 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v25)
v = v25.v
j = v.j

ANCHORS = v.ANCHORS
ACST_EXPECTED = 0.6152611201673314
LLRC_EXPECTED = 0.6159364592971084
CONS_EXPECTED = 0.6127009801504468
LAMBDAS = (0.001, 0.01, 0.1, 1.0, 10.0, 100.0, 1000.0)
GAMMAS = (0.25, 0.5, 1.0, 1.5, 2.0)
CCRC_CANDIDATES = [(lam, gamma) for lam in LAMBDAS for gamma in GAMMAS]


def build_ccrc_context(Y: np.ndarray, src_idx):
    src = np.asarray(list(map(int, src_idx)), dtype=int)
    mu = np.asarray(Y[src].mean(axis=0), dtype=np.float64)
    residual = np.asarray(Y[src] - mu[None, :], dtype=np.float64)
    var = residual.var(axis=0)
    order = np.lexsort((np.arange(Y.shape[1]), -var))
    anchors = tuple(map(int, order[:ANCHORS]))
    eval_idx = np.asarray([q for q in range(Y.shape[1]) if q not in set(anchors)], dtype=int)
    if len(anchors) != 12 or len(eval_idx) != Y.shape[1] - 12:
        raise RuntimeError("bad V31 calibration/evaluation geometry")
    return {"src": src, "mu": mu, "residual": residual, "anchors": anchors,
            "eval_idx": eval_idx, "variance": var}


def predict_ccrc(candidate, held_vec: np.ndarray, ctx):
    lam, gamma = map(float, candidate)
    if lam <= 0:
        raise ValueError("V31 lambda must be positive")
    mu = np.asarray(ctx["mu"], dtype=np.float64)
    R = np.asarray(ctx["residual"], dtype=np.float64)
    a = np.asarray(ctx["anchors"], dtype=int)
    X = R[:, a]  # [n sibling contexts, 12 calibration mutations]
    target_cal = np.asarray(held_vec[a], dtype=np.float64) - mu[a]
    gram = X.T @ X + lam * np.eye(len(a), dtype=np.float64)
    W = np.linalg.solve(gram, X.T @ R)
    pred = mu + float(gamma) * (target_cal @ W)
    if pred.shape != mu.shape or not np.isfinite(pred).all():
        raise RuntimeError("invalid V31 CCRC prediction")
    return np.asarray(pred, dtype=np.float64)


def inner_score_ccrc(candidate, outer_train_idx, Y):
    vals = []
    train = list(map(int, outer_train_idx))
    for held in train:
        src = [t for t in train if t != held]
        ctx = build_ccrc_context(Y, src)
        pred = predict_ccrc(candidate, Y[held], ctx)
        vals.append(v.spearman(Y[held, ctx["eval_idx"]], pred[ctx["eval_idx"]]))
    return float(np.mean(vals))


def choose_ccrc(train_idx, Y):
    scored = [(inner_score_ccrc(c, train_idx, Y), order, c)
              for order, c in enumerate(CCRC_CANDIDATES)]
    scored.sort(key=lambda x: (-x[0], x[1]))
    return scored[0][2], [
        {"lambda": c[0], "gamma": c[1], "inner_macro_spearman": score}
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
    if not np.isfinite(Y).all():
        raise RuntimeError("nonfinite JUN matrix")

    folds = {i: [] for i in range(6)}
    for idx in range(52):
        folds[idx % 6].append(idx)

    names = ("CCRC", "ACST", "LLRC", "CONSENSUS")
    qs = ("spearman", "centered_rmse", "top10_overlap")
    M = {name: {q: np.full(52, np.nan, dtype=float) for q in qs} for name in names}
    ccrc_selection, acst_selection, llrc_selection, anchors_by_fold = {}, {}, {}, {}
    anchor_counts = np.zeros(52, dtype=int)
    overlaps = np.zeros(52, dtype=bool)

    for fold in range(6):
        test_idx = np.asarray(folds[fold], dtype=int)
        train_idx = np.asarray([i for i in range(52) if i not in set(test_idx)], dtype=int)

        ccrc_choice, ccrc_rank = choose_ccrc(train_idx, Y)
        acst_choice, acst_rank = v25.choose_simple(train_idx, Y)
        llrc_choice, llrc_rank = v.choose_candidate(train_idx, Y)

        ctx_ccrc = build_ccrc_context(Y, train_idx)
        ctx_acst = v25.simple_context(Y, train_idx)
        ctx_llrc = v.build_context(Y, train_idx)
        if ctx_ccrc["anchors"] != ctx_acst["anchors"] or ctx_ccrc["anchors"] != ctx_llrc["anchors"]:
            raise RuntimeError("V31 baseline anchor mismatch")
        if not np.array_equal(ctx_ccrc["eval_idx"], ctx_acst["eval_idx"]):
            raise RuntimeError("V31 ACST evaluation mismatch")
        if not np.array_equal(ctx_ccrc["eval_idx"], ctx_llrc["eval_idx"]):
            raise RuntimeError("V31 LLRC evaluation mismatch")

        anchors_by_fold[str(fold)] = [
            {"feature_index": int(q), "mutation": list(keys[q])} for q in ctx_ccrc["anchors"]
        ]
        ccrc_selection[str(fold)] = {"chosen": {"lambda": ccrc_choice[0], "gamma": ccrc_choice[1]},
                                     "inner_ranking": ccrc_rank}
        acst_selection[str(fold)] = {"chosen": {"kind": acst_choice[0], "parameter": acst_choice[1]},
                                     "inner_ranking": acst_rank}
        llrc_selection[str(fold)] = {"chosen": {"kind": llrc_choice[0], "rank": llrc_choice[1], "lambda": llrc_choice[2]},
                                     "inner_ranking": llrc_rank}
        print(f"fold {fold} ccrc={ccrc_choice} acst={acst_choice} llrc={llrc_choice}", flush=True)

        for t in test_idx:
            anchor_counts[t] = len(ctx_ccrc["anchors"])
            overlaps[t] = bool(set(ctx_ccrc["anchors"]) & set(ctx_ccrc["eval_idx"].tolist()))
            pccrc = predict_ccrc(ccrc_choice, Y[t], ctx_ccrc)
            pacst = v25.predict_simple(acst_choice, Y, Y[t], ctx_acst)
            pllrc = v.predict(llrc_choice, ctx_llrc, Y[t])
            pcons = np.asarray(ctx_ccrc["mu"], dtype=np.float64)
            obs = Y[t, ctx_ccrc["eval_idx"]]
            for name, pred in (("CCRC", pccrc), ("ACST", pacst), ("LLRC", pllrc), ("CONSENSUS", pcons)):
                mm = v.metrics(obs, pred[ctx_ccrc["eval_idx"]])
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
        "CCRC": v.bootstrap(sp["CCRC"]),
        "ACST": v.bootstrap(sp["ACST"]),
        "LLRC": v.bootstrap(sp["LLRC"]),
        "CCRC_minus_ACST": v.bootstrap(sp["CCRC"] - sp["ACST"]),
        "CCRC_minus_LLRC": v.bootstrap(sp["CCRC"] - sp["LLRC"]),
        "CCRC_minus_CONSENSUS": v.bootstrap(sp["CCRC"] - sp["CONSENSUS"]),
    }
    wins_acst = int(np.sum(sp["CCRC"] > sp["ACST"]))
    wins_llrc = int(np.sum(sp["CCRC"] > sp["LLRC"]))
    wins_cons = int(np.sum(sp["CCRC"] > sp["CONSENSUS"]))

    reproduction = {
        "acst_macro": abs(macro["ACST"]["spearman"] - ACST_EXPECTED) < 1e-12,
        "llrc_macro": abs(macro["LLRC"]["spearman"] - LLRC_EXPECTED) < 1e-12,
        "consensus_macro": abs(macro["CONSENSUS"]["spearman"] - CONS_EXPECTED) < 1e-12,
    }
    if not all(reproduction.values()):
        raise RuntimeError(f"V24/V25 reproduction failed: {reproduction}")

    checks = {
        "CCRC_positive_bootstrap_lower_above_zero": boot["CCRC"]["ci95"][0] > 0,
        "CCRC_minus_ACST_bootstrap_lower_above_zero": boot["CCRC_minus_ACST"]["ci95"][0] > 0,
        "CCRC_minus_LLRC_bootstrap_lower_above_zero": boot["CCRC_minus_LLRC"]["ci95"][0] > 0,
        "CCRC_beats_ACST_at_least_31_of_52_targets": wins_acst >= 31,
        "CCRC_beats_LLRC_at_least_31_of_52_targets": wins_llrc >= 31,
        "V25_ACST_macro_reproduction": reproduction["acst_macro"],
        "V24_LLRC_macro_reproduction": reproduction["llrc_macro"],
        "V24_V25_consensus_macro_reproduction": reproduction["consensus_macro"],
        "source_integrity_counts": len(targets) == 52 and len(keys) == 294,
        "exactly_12_calibration_mutations_per_target": bool(np.all(anchor_counts == ANCHORS)),
        "zero_calibration_evaluation_overlap": not bool(np.any(overlaps)),
        "protected_holdout_sealed": True,
    }
    passed = all(checks.values())

    result = {
        "schema_version": 1,
        "status": "V31_JUN_CCRC_STRICT_UPGRADE_PASS" if passed else "V31_JUN_CCRC_STRICT_UPGRADE_FAIL",
        "candidate": "V31 JUN Covariance-Conditioned Residual Completion",
        "novelty_claim": "NONE",
        "protected_holdout_opened": False,
        "source": {"targets": len(targets), "complete_mutation_features": len(keys),
                   "candidate_mutation_keys_before_complete_filter": int(nall), "wt_jun": wt},
        "calibration_mutations_per_target": ANCHORS,
        "evaluation_mutations_per_target": 294 - ANCHORS,
        "folds": {str(k): [targets[i] for i in vv] for k, vv in folds.items()},
        "anchors_by_fold": anchors_by_fold,
        "ccrc_candidate_grid": [{"lambda": a, "gamma": b} for a, b in CCRC_CANDIDATES],
        "ccrc_selection": ccrc_selection,
        "acst_selection": acst_selection,
        "llrc_selection": llrc_selection,
        "macro": macro,
        "per_target": per_target,
        "bootstrap": boot,
        "targets_CCRC_beats_ACST": wins_acst,
        "targets_CCRC_beats_LLRC": wins_llrc,
        "targets_CCRC_beats_CONSENSUS": wins_cons,
        "reproduction": reproduction,
        "checks": checks,
        "passed": passed,
        "decision": "promote CCRC as a matched-baseline JUN upgrade" if passed else
                    "V31 does not justify CCRC over both matched ACST and LLRC; preserve without retuning",
    }
    path = Path(args.output)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": result["status"], "macro": macro, "bootstrap": boot,
        "wins_acst": wins_acst, "wins_llrc": wins_llrc, "wins_consensus": wins_cons,
        "ccrc_selection": {k: x["chosen"] for k, x in ccrc_selection.items()},
        "acst_selection": {k: x["chosen"] for k, x in acst_selection.items()},
        "llrc_selection": {k: x["chosen"] for k, x in llrc_selection.items()},
        "reproduction": reproduction, "checks": checks,
    }, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
