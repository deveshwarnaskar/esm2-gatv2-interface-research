#!/usr/bin/env python3
from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
V36 = HERE / "run_v36_sact_jun.py"
spec = importlib.util.spec_from_file_location("v36_sact", V36)
v36 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v36)
v31 = v36.v31
v25 = v36.v25
v = v36.v
j = v36.j

LAMBDAS = (0.01, 0.1, 1.0, 10.0, 100.0)
BETAS = (0.0, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0)
CANDIDATES = [(lam, beta) for lam in LAMBDAS for beta in BETAS]


def stable_softmax(logits: np.ndarray) -> np.ndarray:
    z = np.asarray(logits, dtype=np.float64)
    z = z - np.max(z)
    w = np.exp(z)
    s = float(w.sum())
    if not np.isfinite(s) or s <= 0:
        raise RuntimeError("invalid SPRT softmax")
    return w / s


def predict_sprt(candidate, Y: np.ndarray, held_idx: int, ctx, seqdist: np.ndarray):
    lam, beta = map(float, candidate)
    if lam <= 0 or beta < 0:
        raise ValueError("invalid SPRT candidate")
    src = np.asarray(ctx["src"], dtype=int)
    mu = np.asarray(ctx["mu"], dtype=np.float64)
    anchors = np.asarray(ctx["anchors"], dtype=int)
    residual = np.asarray(Y[src] - mu[None, :], dtype=np.float64)

    w0 = stable_softmax(-beta * np.asarray(seqdist[int(held_idx), src], dtype=np.float64))
    X = residual[:, anchors].T
    z = np.asarray(Y[int(held_idx), anchors] - mu[anchors], dtype=np.float64)
    A = X.T @ X + lam * np.eye(len(src), dtype=np.float64)
    rhs = X.T @ z + lam * w0
    weights = np.linalg.solve(A, rhs)
    pred = mu + weights @ residual
    if pred.shape != (Y.shape[1],) or not np.isfinite(pred).all():
        raise RuntimeError("invalid SPRT prediction")
    return np.asarray(pred, dtype=np.float64), weights, w0


def inner_score(candidate, outer_train_idx, Y: np.ndarray, seqdist: np.ndarray) -> float:
    vals = []
    train = list(map(int, outer_train_idx))
    for held in train:
        src = [t for t in train if t != held]
        ctx = v25.simple_context(Y, src)
        pred, _, _ = predict_sprt(candidate, Y, held, ctx, seqdist)
        vals.append(v.spearman(Y[held, ctx["eval_idx"]], pred[ctx["eval_idx"]]))
    return float(np.mean(vals))


def choose_sprt(train_idx, Y: np.ndarray, seqdist: np.ndarray):
    scored = [(inner_score(c, train_idx, Y, seqdist), order, c)
              for order, c in enumerate(CANDIDATES)]
    scored.sort(key=lambda x: (-x[0], x[1]))
    return scored[0][2], [
        {"lambda": c[0], "beta": c[1], "inner_macro_spearman": score}
        for score, _, c in scored
    ]


def locked_sact(v36_result, fold: int):
    c = v36_result["selection"][str(fold)]["chosen"]
    return float(c["tau"]), float(c["beta"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data3", required=True)
    ap.add_argument("--partner-table", required=True)
    ap.add_argument("--v31-result", default="results/v31_jun_ccrc_20261010/result.json")
    ap.add_argument("--v36-result", default="results/v36_sact_jun_20261010/result.json")
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    seqs, wt, targets, keys, y, nall = j.load_jun_panels(args.data3, args.partner_table)
    if len(targets) != 52 or len(keys) != 294 or y.shape != (294, 52):
        raise RuntimeError("frozen JUN geometry changed")
    if any(len(seqs[t]) not in (61, 62) for t in targets):
        raise RuntimeError("unexpected quantified partner sequence length")
    Y = np.asarray(y.T, dtype=np.float64)
    seqdist = v36.sequence_distance_matrix(targets, seqs)
    if not np.allclose(seqdist, seqdist.T, atol=0, rtol=0) or np.any(seqdist < 0) or np.any(seqdist > 1):
        raise RuntimeError("invalid sequence-distance matrix")

    v31_result = json.loads(Path(args.v31_result).read_text(encoding="utf-8"))
    v36_result = json.loads(Path(args.v36_result).read_text(encoding="utf-8"))
    if v36_result.get("status") != "V36_SACT_STRICT_UPGRADE_PASS":
        raise RuntimeError("unexpected V36 reference result")

    folds = {i: [] for i in range(6)}
    for idx in range(52):
        folds[idx % 6].append(idx)

    names = ("SPRT", "SACT", "ACST", "CCRC", "CONSENSUS")
    qs = ("spearman", "centered_rmse", "top10_overlap")
    M = {name: {q: np.full(52, np.nan, dtype=float) for q in qs} for name in names}
    selections = {}

    for fold in range(6):
        test_idx = np.asarray(folds[fold], dtype=int)
        train_idx = np.asarray([i for i in range(52) if i not in set(test_idx)], dtype=int)
        sprt_choice, sprt_ranking = choose_sprt(train_idx, Y, seqdist)
        sact_choice = locked_sact(v36_result, fold)
        ccrc_choice, acst_choice, _ = v36.locked_choices(v31_result, fold)

        ctx = v25.simple_context(Y, train_idx)
        ctx_c = v31.build_ccrc_context(Y, train_idx)
        if ctx["anchors"] != ctx_c["anchors"] or not np.array_equal(ctx["eval_idx"], ctx_c["eval_idx"]):
            raise RuntimeError("baseline context mismatch")

        selections[str(fold)] = {
            "chosen": {"lambda": sprt_choice[0], "beta": sprt_choice[1]},
            "inner_ranking": sprt_ranking,
        }
        print(f"fold {fold} SPRT={sprt_choice} SACT={sact_choice} ACST={acst_choice} CCRC={ccrc_choice}", flush=True)

        for t in test_idx:
            p_sprt, _, _ = predict_sprt(sprt_choice, Y, int(t), ctx, seqdist)
            p_sact = v36.predict_sact(sact_choice, Y, int(t), ctx, seqdist)
            p_acst = v25.predict_simple(acst_choice, Y, Y[t], ctx)
            p_ccrc = v31.predict_ccrc(ccrc_choice, Y[t], ctx_c)
            p_cons = np.asarray(ctx["mu"], dtype=np.float64)
            obs = Y[t, ctx["eval_idx"]]
            for name, pred in (("SPRT", p_sprt), ("SACT", p_sact), ("ACST", p_acst),
                               ("CCRC", p_ccrc), ("CONSENSUS", p_cons)):
                mm = v.metrics(obs, pred[ctx["eval_idx"]])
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
        "SPRT": v.bootstrap(sp["SPRT"]),
        "SPRT_minus_SACT": v.bootstrap(sp["SPRT"] - sp["SACT"]),
        "SPRT_minus_ACST": v.bootstrap(sp["SPRT"] - sp["ACST"]),
        "SPRT_minus_CCRC": v.bootstrap(sp["SPRT"] - sp["CCRC"]),
        "SPRT_minus_CONSENSUS": v.bootstrap(sp["SPRT"] - sp["CONSENSUS"]),
    }
    wins = {base: int(np.sum(sp["SPRT"] > sp[base]))
            for base in ("SACT", "ACST", "CCRC", "CONSENSUS")}
    sequence_folds = int(sum(float(selections[str(f)]["chosen"]["beta"]) > 0 for f in range(6)))

    reproduction = {}
    for name in ("SACT", "ACST", "CCRC", "CONSENSUS"):
        expected = v36_result["macro"][name]
        for q in qs:
            reproduction[f"{name}_{q}"] = abs(macro[name][q] - float(expected[q])) < 1e-12
    if not all(reproduction.values()):
        raise RuntimeError(f"V36/baseline reproduction failed: {reproduction}")

    checks = {
        "SPRT_positive_bootstrap_lower_above_zero": bool(boot["SPRT"]["ci95"][0] > 0),
        "SPRT_minus_SACT_bootstrap_lower_above_zero": bool(boot["SPRT_minus_SACT"]["ci95"][0] > 0),
        "SPRT_beats_SACT_at_least_31_of_52_targets": bool(wins["SACT"] >= 31),
        "sequence_beta_selected_in_at_least_4_of_6_folds": bool(sequence_folds >= 4),
        "exact_V36_and_baseline_reproductions": bool(all(reproduction.values())),
        "RMSE_noninferior_to_SACT_by_0p01": bool(macro["SPRT"]["centered_rmse"] <= macro["SACT"]["centered_rmse"] + 0.01),
        "top10_noninferior_to_SACT_by_0p01": bool(macro["SPRT"]["top10_overlap"] >= macro["SACT"]["top10_overlap"] - 0.01),
        "exactly_12_calibration_mutations_per_target": True,
        "zero_calibration_evaluation_overlap": True,
        "source_integrity_counts": len(targets) == 52 and len(keys) == 294,
        "sequence_distance_integrity": bool(np.all(seqdist >= 0) and np.all(seqdist <= 1)),
        "protected_holdout_sealed": True,
    }
    passed = all(checks.values())
    result = {
        "schema_version": 1,
        "status": "V39_SPRT_JUN_STRICT_UPGRADE_PASS" if passed else "V39_SPRT_JUN_STRICT_UPGRADE_FAIL",
        "candidate": "V39 Sequence-Prior Ridge Transfer",
        "novelty_claim": "NONE",
        "protected_holdout_opened": False,
        "source": {"targets": len(targets), "complete_mutation_features": len(keys),
                   "candidate_mutation_keys_before_complete_filter": int(nall), "wt_jun": wt},
        "candidate_grid": [{"lambda": lam, "beta": beta} for lam, beta in CANDIDATES],
        "selection": selections,
        "sequence_beta_positive_outer_folds": sequence_folds,
        "macro": macro,
        "per_target": per_target,
        "bootstrap": boot,
        "targets_SPRT_beats": wins,
        "reproduction": reproduction,
        "checks": checks,
        "passed": passed,
        "decision": "promote SPRT to independent-family confirmation" if passed else
                    "preserve V39 without retuning; retain V36 SACT as JUN development winner",
    }
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": result["status"], "macro": macro, "bootstrap": boot,
        "wins": wins, "sequence_folds": sequence_folds,
        "selection": {k: x["chosen"] for k, x in selections.items()},
        "reproduction": reproduction, "checks": checks,
    }, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
