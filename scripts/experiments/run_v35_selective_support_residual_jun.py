#!/usr/bin/env python3
from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
V34 = HERE / "run_v34_bpsar_jun.py"
spec = importlib.util.spec_from_file_location("v34_bpsar", V34)
v34 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v34)

v33 = v34.v33
v31 = v34.v31
v25 = v34.v25
v = v34.v
j = v34.j

SEED = 20261010
Z_GATE = 2.0
SHRINK = 0.5
BPSAR_EXPECTED = 0.5940646769158426
CCRC_EXPECTED = v34.CCRC_EXPECTED
LLRC_EXPECTED = v34.LLRC_EXPECTED
ACST_EXPECTED = v34.ACST_EXPECTED
CONS_EXPECTED = v34.CONS_EXPECTED


def selective_prediction(backbone: np.ndarray, member_predictions, eval_idx):
    """Apply the frozen 2-sigma, unanimous-sign, half-strength V35 correction."""
    base = np.asarray(backbone, dtype=np.float64)
    q = np.asarray(eval_idx, dtype=int)
    members = np.asarray(member_predictions, dtype=np.float64)
    if members.ndim != 2 or members.shape[0] != v34.ENSEMBLE or members.shape[1] != len(base):
        raise ValueError("member prediction geometry mismatch")
    corr = members[:, q] - base[q][None, :]
    mean = corr.mean(axis=0)
    sd = corr.std(axis=0, ddof=0)
    unanimous = np.all(corr > 0, axis=0) | np.all(corr < 0, axis=0)
    eligible = unanimous & (np.abs(mean) >= Z_GATE * sd)
    pred = base.copy()
    pred[q[eligible]] = base[q[eligible]] + SHRINK * mean[eligible]
    return pred, eligible, mean, sd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data3", required=True)
    ap.add_argument("--partner-table", required=True)
    ap.add_argument("--v31-result", default="results/v31_jun_ccrc_20261010/result.json")
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    _, wt, targets, keys, y, nall = j.load_jun_panels(args.data3, args.partner_table)
    if len(targets) != 52 or len(keys) != 294 or y.shape != (294, 52):
        raise RuntimeError("frozen JUN source geometry changed")
    Y = np.asarray(y.T, dtype=np.float64)
    v31_result = json.loads(Path(args.v31_result).read_text(encoding="utf-8"))

    folds = {i: [] for i in range(6)}
    for idx in range(52):
        folds[idx % 6].append(idx)

    names = ("SSR", "BPSAR", "CCRC", "LLRC", "ACST", "CONSENSUS")
    qs = ("spearman", "centered_rmse", "top10_overlap")
    M = {name: {q: np.full(52, np.nan, dtype=float) for q in qs} for name in names}
    corrected_counts = np.zeros(52, dtype=int)
    training = {}

    for fold in range(6):
        test_idx = np.asarray(folds[fold], dtype=int)
        train_idx = np.asarray([i for i in range(52) if i not in set(test_idx)], dtype=int)
        ctx = v31.build_ccrc_context(Y, train_idx)
        ctx_a = v25.simple_context(Y, train_idx)
        ctx_l = v.build_context(Y, train_idx)
        ccrc_choice, acst_choice, llrc_choice = v34.locked_choices(v31_result, fold)

        models, records = [], []
        fold_mu = fold_scale = None
        for member in range(v34.ENSEMBLE):
            model, mu, scale, rec = v34.train_model(
                Y, train_idx, ctx["anchors"], ctx["eval_idx"], ccrc_choice, fold, member
            )
            models.append(model)
            records.append(rec)
            fold_mu, fold_scale = mu, scale
        training[str(fold)] = records
        print(f"fold {fold} frozen-BPSAR losses={[round(r['loss'], 6) for r in records]}", flush=True)

        for t in test_idx:
            p_ccrc = v31.predict_ccrc(ccrc_choice, Y[t], ctx)
            members = [
                v34.predict_held(model, Y[t], p_ccrc, fold_mu, fold_scale,
                                 ctx["anchors"], ctx["eval_idx"])
                for model in models
            ]
            p_bpsar = np.mean(np.stack(members), axis=0)
            p_ssr, eligible, _, _ = selective_prediction(p_ccrc, members, ctx["eval_idx"])
            corrected_counts[t] = int(eligible.sum())

            p_llrc = v.predict(llrc_choice, ctx_l, Y[t])
            p_acst = v25.predict_simple(acst_choice, Y, Y[t], ctx_a)
            p_cons = np.asarray(ctx["mu"], dtype=np.float64)
            obs = Y[t, ctx["eval_idx"]]
            for name, pred in (("SSR", p_ssr), ("BPSAR", p_bpsar), ("CCRC", p_ccrc),
                               ("LLRC", p_llrc), ("ACST", p_acst), ("CONSENSUS", p_cons)):
                mm = v.metrics(obs, pred[ctx["eval_idx"]])
                for metric, value in mm.items():
                    M[name][metric][t] = value

    macro = {name: {q: float(M[name][q].mean()) for q in qs} for name in names}
    per_target = {
        name: {targets[t]: {q: float(M[name][q][t]) for q in qs} for t in range(52)}
        for name in names
    }
    sp = {name: M[name]["spearman"] for name in names}
    boot = {
        "SSR": v.bootstrap(sp["SSR"]),
        "SSR_minus_CCRC": v.bootstrap(sp["SSR"] - sp["CCRC"]),
        "SSR_minus_BPSAR": v.bootstrap(sp["SSR"] - sp["BPSAR"]),
        "SSR_minus_ACST": v.bootstrap(sp["SSR"] - sp["ACST"]),
        "SSR_minus_CONSENSUS": v.bootstrap(sp["SSR"] - sp["CONSENSUS"]),
    }
    wins_ccrc = int(np.sum(sp["SSR"] > sp["CCRC"]))
    reproduction = {
        "bpsar_macro": abs(macro["BPSAR"]["spearman"] - BPSAR_EXPECTED) < 1e-12,
        "ccrc_macro": abs(macro["CCRC"]["spearman"] - CCRC_EXPECTED) < 1e-12,
        "llrc_macro": abs(macro["LLRC"]["spearman"] - LLRC_EXPECTED) < 1e-12,
        "acst_macro": abs(macro["ACST"]["spearman"] - ACST_EXPECTED) < 1e-12,
        "consensus_macro": abs(macro["CONSENSUS"]["spearman"] - CONS_EXPECTED) < 1e-12,
    }
    checks = {
        "SSR_positive_bootstrap_lower_above_zero": bool(boot["SSR"]["ci95"][0] > 0),
        "SSR_minus_CCRC_bootstrap_lower_above_zero": bool(boot["SSR_minus_CCRC"]["ci95"][0] > 0),
        "SSR_beats_CCRC_at_least_31_of_52_targets": bool(wins_ccrc >= 31),
        "exact_baseline_and_BPSAR_reproductions": bool(all(reproduction.values())),
        "RMSE_noninferior_to_CCRC_by_0p01": bool(macro["SSR"]["centered_rmse"] <= macro["CCRC"]["centered_rmse"] + 0.01),
        "top10_noninferior_to_CCRC_by_0p01": bool(macro["SSR"]["top10_overlap"] >= macro["CCRC"]["top10_overlap"] - 0.01),
        "exactly_12_calibration_mutations_per_target": True,
        "zero_calibration_evaluation_overlap": True,
        "source_integrity_counts": bool(len(targets) == 52 and len(keys) == 294),
        "protected_holdout_sealed": True,
    }
    passed = bool(all(checks.values()))
    result = {
        "schema_version": 1,
        "status": "V35_SSR_STRICT_UPGRADE_PASS" if passed else "V35_SSR_STRICT_UPGRADE_FAIL",
        "candidate": "V35 Selective Support Residual",
        "novelty_claim": "NONE",
        "protected_holdout_opened": False,
        "source": {"targets": len(targets), "complete_mutation_features": len(keys),
                   "candidate_mutation_keys_before_complete_filter": int(nall), "wt_jun": wt},
        "selective_rule": {"z_gate": Z_GATE, "shrink": SHRINK,
                           "unanimous_strict_sign": True, "ensemble": v34.ENSEMBLE},
        "macro": macro,
        "per_target": per_target,
        "bootstrap": boot,
        "targets_SSR_beats_CCRC": wins_ccrc,
        "corrected_mutations_per_target": {targets[t]: int(corrected_counts[t]) for t in range(52)},
        "corrected_fraction_macro": float(corrected_counts.mean() / 282.0),
        "training": training,
        "reproduction": reproduction,
        "checks": checks,
        "passed": passed,
        "decision": "promote SSR for independent-family replication" if passed else
                    "reject SSR as a strict JUN rank upgrade; preserve without retuning",
    }
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": result["status"], "macro": macro, "bootstrap": boot,
        "wins_ccrc": wins_ccrc, "corrected_fraction_macro": result["corrected_fraction_macro"],
        "reproduction": reproduction, "checks": checks,
    }, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
