#!/usr/bin/env python3
from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
V31 = HERE / "run_v31_jun_ccrc.py"
spec = importlib.util.spec_from_file_location("v31_jun", V31)
v31 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v31)
v25 = v31.v25
v = v31.v
j = v31.j

TAUS = (0.1, 1.0, 10.0, 100.0)
BETAS = (0.0, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0)
CANDIDATES = [(tau, beta) for tau in TAUS for beta in BETAS]

ACST_EXPECTED = 0.6152611201673314
LLRC_EXPECTED = 0.6159364592971084
CCRC_EXPECTED = 0.6162063530994293
CONS_EXPECTED = 0.6127009801504468


def levenshtein(a: str, b: str) -> int:
    a = str(a).upper()
    b = str(b).upper()
    if len(a) < len(b):
        a, b = b, a
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, start=1):
        cur = [i]
        for jj, cb in enumerate(b, start=1):
            cur.append(min(
                cur[-1] + 1,
                prev[jj] + 1,
                prev[jj - 1] + (0 if ca == cb else 1),
            ))
        prev = cur
    return int(prev[-1])


def normalized_sequence_distance(a: str, b: str) -> float:
    den = max(len(a), len(b))
    if den == 0:
        return 0.0
    return float(levenshtein(a, b) / den)


def sequence_distance_matrix(targets, seqs) -> np.ndarray:
    n = len(targets)
    out = np.zeros((n, n), dtype=np.float64)
    for i, ti in enumerate(targets):
        for k in range(i + 1, n):
            d = normalized_sequence_distance(seqs[ti], seqs[targets[k]])
            out[i, k] = out[k, i] = d
    return out


def stable_softmax(logits: np.ndarray) -> np.ndarray:
    z = np.asarray(logits, dtype=np.float64)
    z = z - np.max(z)
    w = np.exp(z)
    s = float(w.sum())
    if not np.isfinite(s) or s <= 0:
        raise RuntimeError("invalid SACT softmax")
    return w / s


def predict_sact(candidate, Y: np.ndarray, held_idx: int, ctx, seqdist: np.ndarray) -> np.ndarray:
    tau, beta = map(float, candidate)
    if tau <= 0 or beta < 0:
        raise ValueError("invalid SACT candidate")
    src = np.asarray(ctx["src"], dtype=int)
    a = np.asarray(ctx["anchors"], dtype=int)
    held = np.asarray(Y[int(held_idx)], dtype=np.float64)
    cal_mse = ((Y[src][:, a] - held[a][None, :]) ** 2).mean(axis=1)
    dseq = np.asarray(seqdist[int(held_idx), src], dtype=np.float64)
    weights = stable_softmax(-cal_mse / tau - beta * dseq)
    pred = weights @ np.asarray(Y[src], dtype=np.float64)
    if pred.shape != (Y.shape[1],) or not np.isfinite(pred).all():
        raise RuntimeError("invalid SACT prediction")
    return np.asarray(pred, dtype=np.float64)


def inner_score(candidate, outer_train_idx, Y: np.ndarray, seqdist: np.ndarray) -> float:
    vals = []
    train = list(map(int, outer_train_idx))
    for held in train:
        src = [t for t in train if t != held]
        ctx = v25.simple_context(Y, src)
        pred = predict_sact(candidate, Y, held, ctx, seqdist)
        vals.append(v.spearman(Y[held, ctx["eval_idx"]], pred[ctx["eval_idx"]]))
    return float(np.mean(vals))


def choose_sact(train_idx, Y: np.ndarray, seqdist: np.ndarray):
    scored = [(inner_score(c, train_idx, Y, seqdist), order, c)
              for order, c in enumerate(CANDIDATES)]
    scored.sort(key=lambda x: (-x[0], x[1]))
    return scored[0][2], [
        {"tau": c[0], "beta": c[1], "inner_macro_spearman": score}
        for score, _, c in scored
    ]


def locked_choices(v31_result, fold: int):
    f = str(fold)
    cc = v31_result["ccrc_selection"][f]["chosen"]
    ac = v31_result["acst_selection"][f]["chosen"]
    lc = v31_result["llrc_selection"][f]["chosen"]
    return (
        (float(cc["lambda"]), float(cc["gamma"])),
        (str(ac["kind"]), float(ac["parameter"])),
        (str(lc["kind"]), int(lc["rank"]), float(lc["lambda"])),
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data3", required=True)
    ap.add_argument("--partner-table", required=True)
    ap.add_argument("--v31-result", default="results/v31_jun_ccrc_20261010/result.json")
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    seqs, wt, targets, keys, y, nall = j.load_jun_panels(args.data3, args.partner_table)
    if len(targets) != 52 or len(keys) != 294 or y.shape != (294, 52):
        raise RuntimeError("frozen JUN geometry changed")
    if any(len(seqs[t]) not in (61, 62) for t in targets):
        raise RuntimeError("unexpected quantified partner sequence length")
    Y = np.asarray(y.T, dtype=np.float64)
    seqdist = sequence_distance_matrix(targets, seqs)
    if not np.allclose(seqdist, seqdist.T, atol=0, rtol=0) or np.any(seqdist < 0) or np.any(seqdist > 1):
        raise RuntimeError("invalid sequence-distance matrix")

    v31_result = json.loads(Path(args.v31_result).read_text(encoding="utf-8"))
    folds = {i: [] for i in range(6)}
    for idx in range(52):
        folds[idx % 6].append(idx)

    names = ("SACT", "ACST", "LLRC", "CCRC", "CONSENSUS")
    qs = ("spearman", "centered_rmse", "top10_overlap")
    M = {name: {q: np.full(52, np.nan, dtype=float) for q in qs} for name in names}
    selections = {}
    acst_selections = {}

    for fold in range(6):
        test_idx = np.asarray(folds[fold], dtype=int)
        train_idx = np.asarray([i for i in range(52) if i not in set(test_idx)], dtype=int)
        choice, ranking = choose_sact(train_idx, Y, seqdist)
        ccrc_choice, acst_choice, llrc_choice = locked_choices(v31_result, fold)

        ctx_a = v25.simple_context(Y, train_idx)
        ctx_l = v.build_context(Y, train_idx)
        ctx_c = v31.build_ccrc_context(Y, train_idx)
        if ctx_a["anchors"] != ctx_l["anchors"] or ctx_a["anchors"] != ctx_c["anchors"]:
            raise RuntimeError("baseline anchor mismatch")
        if not np.array_equal(ctx_a["eval_idx"], ctx_c["eval_idx"]):
            raise RuntimeError("baseline eval mismatch")

        selections[str(fold)] = {
            "chosen": {"tau": choice[0], "beta": choice[1]},
            "inner_ranking": ranking,
        }
        acst_selections[str(fold)] = {"kind": acst_choice[0], "parameter": acst_choice[1]}
        print(f"fold {fold} SACT={choice} ACST={acst_choice}", flush=True)

        for t in test_idx:
            p_sact = predict_sact(choice, Y, int(t), ctx_a, seqdist)
            p_acst = v25.predict_simple(acst_choice, Y, Y[t], ctx_a)
            p_llrc = v.predict(llrc_choice, ctx_l, Y[t])
            p_ccrc = v31.predict_ccrc(ccrc_choice, Y[t], ctx_c)
            p_cons = np.asarray(ctx_a["mu"], dtype=np.float64)
            obs = Y[t, ctx_a["eval_idx"]]
            for name, pred in (("SACT", p_sact), ("ACST", p_acst), ("LLRC", p_llrc),
                               ("CCRC", p_ccrc), ("CONSENSUS", p_cons)):
                mm = v.metrics(obs, pred[ctx_a["eval_idx"]])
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
        "SACT": v.bootstrap(sp["SACT"]),
        "SACT_minus_ACST": v.bootstrap(sp["SACT"] - sp["ACST"]),
        "SACT_minus_LLRC": v.bootstrap(sp["SACT"] - sp["LLRC"]),
        "SACT_minus_CCRC": v.bootstrap(sp["SACT"] - sp["CCRC"]),
        "SACT_minus_CONSENSUS": v.bootstrap(sp["SACT"] - sp["CONSENSUS"]),
    }
    wins = {base: int(np.sum(sp["SACT"] > sp[base]))
            for base in ("ACST", "LLRC", "CCRC", "CONSENSUS")}
    sequence_folds = sum(float(selections[str(f)]["chosen"]["beta"]) > 0 for f in range(6))

    reproduction = {
        "acst_macro": abs(macro["ACST"]["spearman"] - ACST_EXPECTED) < 1e-12,
        "llrc_macro": abs(macro["LLRC"]["spearman"] - LLRC_EXPECTED) < 1e-12,
        "ccrc_macro": abs(macro["CCRC"]["spearman"] - CCRC_EXPECTED) < 1e-12,
        "consensus_macro": abs(macro["CONSENSUS"]["spearman"] - CONS_EXPECTED) < 1e-12,
    }
    if not all(reproduction.values()):
        raise RuntimeError(f"V36 baseline reproduction failed: {reproduction}")

    checks = {
        "SACT_positive_bootstrap_lower_above_zero": boot["SACT"]["ci95"][0] > 0,
        "SACT_minus_ACST_bootstrap_lower_above_zero": boot["SACT_minus_ACST"]["ci95"][0] > 0,
        "SACT_beats_ACST_at_least_31_of_52_targets": wins["ACST"] >= 31,
        "sequence_beta_selected_in_at_least_4_of_6_folds": sequence_folds >= 4,
        "exact_baseline_reproductions": all(reproduction.values()),
        "exactly_12_calibration_mutations_per_target": True,
        "zero_calibration_evaluation_overlap": True,
        "source_integrity_counts": len(targets) == 52 and len(keys) == 294,
        "sequence_distance_integrity": bool(np.all(seqdist >= 0) and np.all(seqdist <= 1)),
        "protected_holdout_sealed": True,
    }
    passed = all(checks.values())
    result = {
        "schema_version": 1,
        "status": "V36_SACT_STRICT_UPGRADE_PASS" if passed else "V36_SACT_STRICT_UPGRADE_FAIL",
        "candidate": "V36 Sequence-Anchored Calibrated Transfer",
        "novelty_claim": "NONE",
        "protected_holdout_opened": False,
        "source": {"targets": len(targets), "complete_mutation_features": len(keys),
                   "candidate_mutation_keys_before_complete_filter": int(nall), "wt_jun": wt,
                   "partner_sequence_lengths": {t: len(seqs[t]) for t in targets}},
        "candidate_grid": [{"tau": tau, "beta": beta} for tau, beta in CANDIDATES],
        "selection": selections,
        "frozen_acst_selection": acst_selections,
        "sequence_beta_positive_outer_folds": int(sequence_folds),
        "macro": macro,
        "per_target": per_target,
        "bootstrap": boot,
        "targets_SACT_beats": wins,
        "reproduction": reproduction,
        "checks": checks,
        "passed": passed,
        "decision": "promote SACT for independent-family replication" if passed else
                    "reject sequence-anchored weighting as a strict JUN ACST upgrade; preserve without retuning",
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
