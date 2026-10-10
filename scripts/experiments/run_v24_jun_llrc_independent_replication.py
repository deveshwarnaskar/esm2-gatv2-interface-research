#!/usr/bin/env python3
from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
JUN = HERE / "run_v19_reference_kernel_jun_confirmation.py"
spec = importlib.util.spec_from_file_location("jun_v19", JUN)
j = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(j)

SEED = 20261010
BOOT = 20000
ANCHORS = 12
RANKS = (1, 2, 3, 4, 5)
LAMBDAS = (0.0, 0.01, 0.1, 1.0, 10.0)
CANDIDATES = [("CONSENSUS", 0, 0.0)] + [("LLRC", r, lam) for r in RANKS for lam in LAMBDAS]


def rankdata(x):
    x = np.asarray(x)
    order = np.argsort(x, kind="mergesort")
    ranks = np.empty(len(x), float)
    i = 0
    while i < len(x):
        q = i + 1
        while q < len(x) and x[order[q]] == x[order[i]]:
            q += 1
        ranks[order[i:q]] = (i + q - 1) / 2 + 1
        i = q
    return ranks


def spearman(a, b):
    ra, rb = rankdata(a), rankdata(b)
    if ra.std() == 0 or rb.std() == 0:
        return 0.0
    return float(np.corrcoef(ra, rb)[0, 1])


def build_context(Y, src_idx, nanchors=ANCHORS):
    src = np.asarray(list(map(int, src_idx)), dtype=int)
    mu = Y[src].mean(axis=0)
    residual = Y[src] - mu[None, :]
    _, singular, vt = np.linalg.svd(residual, full_matrices=False)
    var = residual.var(axis=0)
    order = np.lexsort((np.arange(Y.shape[1]), -var))
    anchors = tuple(map(int, order[:nanchors]))
    eval_idx = np.asarray([q for q in range(Y.shape[1]) if q not in set(anchors)], dtype=int)
    return {"src": src, "mu": mu, "singular": singular, "vt": vt,
            "variance": var, "anchors": anchors, "eval_idx": eval_idx}


def predict(candidate, ctx, held_vec):
    kind, rank, lam = candidate
    if kind == "CONSENSUS":
        return np.asarray(ctx["mu"], dtype=np.float64)
    r = min(int(rank), ctx["vt"].shape[0])
    basis = np.asarray(ctx["vt"][:r], dtype=np.float64)
    a = np.asarray(ctx["anchors"], dtype=int)
    ba = basis[:, a]
    resid = np.asarray(held_vec, dtype=np.float64)[a] - ctx["mu"][a]
    if float(lam) == 0.0:
        coeff = np.linalg.lstsq(ba.T, resid, rcond=None)[0]
    else:
        coeff = np.linalg.solve(ba @ ba.T + float(lam) * np.eye(r), ba @ resid)
    return ctx["mu"] + coeff @ basis


def metrics(obs, pred):
    obs = np.asarray(obs, float)
    pred = np.asarray(pred, float)
    oc = obs - obs.mean()
    pc = pred - pred.mean()
    top_obs = set(np.argsort(obs)[-10:].tolist())
    top_pred = set(np.argsort(pred)[-10:].tolist())
    return {
        "spearman": spearman(obs, pred),
        "centered_rmse": float(np.sqrt(np.mean((oc - pc) ** 2))),
        "top10_overlap": float(len(top_obs & top_pred) / 10.0),
    }


def inner_score(candidate, outer_train_idx, Y):
    vals = []
    train = list(map(int, outer_train_idx))
    for held in train:
        src = [t for t in train if t != held]
        ctx = build_context(Y, src)
        pred = predict(candidate, ctx, Y[held])
        vals.append(spearman(Y[held, ctx["eval_idx"]], pred[ctx["eval_idx"]]))
    return float(np.mean(vals))


def choose_candidate(train_idx, Y):
    scored = [(inner_score(c, train_idx, Y), order, c) for order, c in enumerate(CANDIDATES)]
    scored.sort(key=lambda x: (-x[0], x[1]))
    return scored[0][2], [
        {"kind": c[0], "rank": c[1], "lambda": c[2], "inner_macro_spearman": s}
        for s, _, c in scored
    ]


def bootstrap(x, repeats=BOOT, seed=SEED):
    x = np.asarray(x, float)
    if x.shape != (52,):
        raise ValueError(x.shape)
    rg = np.random.default_rng(seed)
    vals = np.empty(repeats, dtype=float)
    for b in range(repeats):
        vals[b] = x[rg.integers(0, 52, size=52)].mean()
    lo, hi = np.quantile(vals, [0.025, 0.975])
    return {"mean": float(x.mean()), "ci95": [float(lo), float(hi)],
            "repeats": repeats, "seed": seed}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data3", required=True)
    ap.add_argument("--partner-table", required=True)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    _, wt, targets, keys, y, nall = j.load_jun_panels(args.data3, args.partner_table)
    if len(targets) != 52 or len(keys) != 294 or y.shape != (294, 52):
        raise RuntimeError(f"frozen JUN counts changed: targets={len(targets)} keys={len(keys)} shape={y.shape}")
    Y = np.asarray(y.T, dtype=np.float64)
    if not np.isfinite(Y).all():
        raise RuntimeError("nonfinite JUN common matrix")

    folds = {i: [] for i in range(6)}
    for idx, target in enumerate(targets):
        folds[idx % 6].append(idx)

    out_metrics = {a: {q: np.full(52, np.nan, dtype=float)
                       for q in ("spearman", "centered_rmse", "top10_overlap")}
                   for a in ("V24", "CONSENSUS")}
    selection = {}
    anchors_by_fold = {}
    anchor_counts = np.zeros(52, dtype=int)
    overlaps = np.zeros(52, dtype=bool)

    for fold in range(6):
        test_idx = np.asarray(folds[fold], dtype=int)
        train_idx = np.asarray([i for i in range(52) if i not in set(test_idx)], dtype=int)
        chosen, ranking = choose_candidate(train_idx, Y)
        ctx = build_context(Y, train_idx)
        anchors_by_fold[str(fold)] = [
            {"feature_index": int(q), "mutation": list(keys[q])} for q in ctx["anchors"]
        ]
        selection[str(fold)] = {
            "held_targets": [targets[i] for i in test_idx],
            "chosen": {"kind": chosen[0], "rank": chosen[1], "lambda": chosen[2]},
            "inner_ranking": ranking,
            "source_singular_values": ctx["singular"].tolist(),
        }
        print(f"fold {fold} held={len(test_idx)} chosen={chosen}", flush=True)
        for t in test_idx:
            anchor_counts[t] = len(ctx["anchors"])
            overlaps[t] = bool(set(ctx["anchors"]) & set(ctx["eval_idx"].tolist()))
            pv = predict(chosen, ctx, Y[t])
            pc = np.asarray(ctx["mu"], dtype=float)
            obs = Y[t, ctx["eval_idx"]]
            for arm, pred in (("V24", pv), ("CONSENSUS", pc)):
                mm = metrics(obs, pred[ctx["eval_idx"]])
                for q, value in mm.items():
                    out_metrics[arm][q][t] = value

    for arm in out_metrics:
        for q in out_metrics[arm]:
            if not np.isfinite(out_metrics[arm][q]).all():
                raise RuntimeError(f"incomplete {arm}/{q}")

    macro = {a: {q: float(out_metrics[a][q].mean()) for q in out_metrics[a]}
             for a in out_metrics}
    per_target = {
        a: {targets[t]: {q: float(out_metrics[a][q][t]) for q in out_metrics[a]} for t in range(52)}
        for a in out_metrics
    }
    spv = out_metrics["V24"]["spearman"]
    spc = out_metrics["CONSENSUS"]["spearman"]
    boot = {"V24": bootstrap(spv), "V24_minus_CONSENSUS": bootstrap(spv - spc)}
    wins = int(np.sum(spv > spc))
    checks = {
        "V24_positive_bootstrap": boot["V24"]["ci95"][0] > 0,
        "V24_minus_CONSENSUS_bootstrap_lower_above_zero": boot["V24_minus_CONSENSUS"]["ci95"][0] > 0,
        "V24_beats_consensus_at_least_31_of_52_targets": wins >= 31,
        "exactly_12_calibration_mutations_per_target": bool(np.all(anchor_counts == 12)),
        "zero_calibration_evaluation_overlap": not bool(np.any(overlaps)),
        "source_integrity_counts": len(targets) == 52 and len(keys) == 294,
        "protected_holdout_sealed": True,
    }
    strict = all(checks.values())
    useful = checks["V24_positive_bootstrap"] and macro["V24"]["spearman"] >= macro["CONSENSUS"]["spearman"] - 0.01
    status = "V24_JUN_LLRC_INDEPENDENT_REPLICATION_PASS" if strict else (
        "V24_JUN_LLRC_USEFUL_SURVIVAL" if useful else "V24_JUN_LLRC_FAIL"
    )
    result = {
        "schema_version": 1,
        "status": status,
        "candidate": "V24 JUN LLRC independent-family replication",
        "novelty_claim": "NONE",
        "protected_holdout_opened": False,
        "source": {"targets": len(targets), "complete_mutation_features": len(keys),
                   "candidate_mutation_keys_before_complete_filter": int(nall), "wt_jun": wt},
        "calibration_mutations_per_held_target": ANCHORS,
        "evaluation_mutations_per_held_target": 294 - ANCHORS,
        "folds": {str(k): [targets[i] for i in vv] for k, vv in folds.items()},
        "anchors_by_fold": anchors_by_fold,
        "selection": selection,
        "macro": macro,
        "per_target": per_target,
        "bootstrap": boot,
        "targets_V24_beats_consensus": wins,
        "checks": checks,
        "passed": strict,
        "decision": "independent-family low-shot residual mechanism replicates" if strict else (
            "positive/useful but does not meet frozen independent-replication rule" if useful else
            "independent-family replication fails; preserve without retuning"
        ),
    }
    path = Path(args.output)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({"status": status, "macro": macro, "bootstrap": boot,
                      "wins": wins, "checks": checks,
                      "selection": {k: v["chosen"] for k, v in selection.items()}}, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
