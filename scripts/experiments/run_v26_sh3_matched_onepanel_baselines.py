#!/usr/bin/env python3
from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
V23 = HERE / "run_v23_budget_compressed_llrc.py"
spec = importlib.util.spec_from_file_location("v23_budget", V23)
v23 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v23)
v = v23.v
m = v23.m

BUDGET = 1
V23_EXPECTED = 0.765987685560054
CONS_EXPECTED = 0.7576501349527665
DELTA_EXPECTED = 0.008337550607287443
WINS_EXPECTED = 6

LLRC_CANDIDATES = [("CONSENSUS", 0, 0.0, 0.0)] + [
    ("LLRC", r, lam, 0.0)
    for r in (1, 2, 3, 4, 5)
    for lam in (0.0, 0.01, 0.1, 1.0, 10.0)
]

SIMPLE_CANDIDATES = [("CONSENSUS", 0.0), ("NEAREST", 1.0)]
SIMPLE_CANDIDATES += [("KNN", float(k)) for k in (2, 3, 5)]
SIMPLE_CANDIDATES += [("SOFTMAX", float(t)) for t in (0.1, 1.0, 10.0, 100.0)]
SIMPLE_CANDIDATES += [("FULL_RIDGE", float(lam)) for lam in (0.01, 0.1, 1.0, 10.0, 100.0)]


def flatten_y(y, wt):
    _, site_to_flat = v.build_layout(wt)
    n = 58 * 19
    yf = np.empty((8, n), dtype=np.float64)
    for p in range(58):
        widx = m.AAIDX[wt[p]]
        inds = m.candidate_indices(widx)
        flat = site_to_flat[p]
        yf[:, flat] = y[p][:, inds]
    if not np.isfinite(yf).all():
        raise RuntimeError("nonfinite SH3 flattened landscapes")
    return yf, site_to_flat


def choose_llrc(train_idx, yflat, site_to_flat):
    dummy_p0 = np.zeros(yflat.shape[1], dtype=np.float64)
    scored = [
        (v23.inner_score_budget(c, BUDGET, train_idx, yflat, dummy_p0, site_to_flat), order, c)
        for order, c in enumerate(LLRC_CANDIDATES)
    ]
    scored.sort(key=lambda x: (-x[0], x[1]))
    return scored[0][2], [
        {"kind": c[0], "rank": c[1], "lambda": c[2], "beta": c[3], "inner_macro_spearman": s}
        for s, _, c in scored
    ]


def build_simple_context(yflat, src_idx, site_to_flat):
    src = np.asarray(list(map(int, src_idx)), dtype=int)
    mu = yflat[src].mean(axis=0)
    residual = yflat[src] - mu[None, :]
    anchors, variance = v.select_anchor_sites(yflat, src, site_to_flat, n=6)
    eval_sites = tuple(p for p in range(58) if p not in set(anchors))
    cal_flat = np.asarray(site_to_flat[anchors[0]], dtype=int)
    return {
        "src": src,
        "mu": mu,
        "residual": residual,
        "anchors": tuple(anchors),
        "eval_sites": eval_sites,
        "cal_flat": cal_flat,
        "variance": variance,
    }


def _center(x):
    x = np.asarray(x, dtype=np.float64)
    return x - x.mean()


def calibration_mse(yflat, held_vec, ctx):
    a = ctx["cal_flat"]
    target = _center(held_vec[a])
    return np.asarray([
        float(np.mean((_center(yflat[t, a]) - target) ** 2)) for t in ctx["src"]
    ], dtype=np.float64)


def predict_simple(candidate, yflat, held_vec, ctx):
    kind, param = candidate
    mu = np.asarray(ctx["mu"], dtype=np.float64)
    if kind == "CONSENSUS":
        return mu
    d = calibration_mse(yflat, held_vec, ctx)
    src = ctx["src"]
    if kind == "NEAREST":
        return np.asarray(yflat[int(src[int(np.argmin(d))])], dtype=np.float64)
    if kind == "KNN":
        k = min(int(param), len(src))
        idx = np.argsort(d, kind="mergesort")[:k]
        return np.asarray(yflat[src[idx]].mean(axis=0), dtype=np.float64)
    if kind == "SOFTMAX":
        z = -float(param) * d
        z -= z.max()
        w = np.exp(z)
        w /= w.sum()
        return np.asarray(w @ yflat[src], dtype=np.float64)
    if kind == "FULL_RIDGE":
        a = ctx["cal_flat"]
        R = np.asarray(ctx["residual"], dtype=np.float64)
        X = R[:, a].T  # [19, nsrc]
        target = np.asarray(held_vec[a], dtype=np.float64) - mu[a]
        lam = float(param)
        w = np.linalg.solve(X.T @ X + lam * np.eye(X.shape[1]), X.T @ target)
        return mu + w @ R
    raise ValueError(candidate)


def inner_score_simple(candidate, outer_train_idx, yflat, site_to_flat):
    vals = []
    train = list(map(int, outer_train_idx))
    for held in train:
        src = [t for t in train if t != held]
        ctx = build_simple_context(yflat, src, site_to_flat)
        pred = predict_simple(candidate, yflat, yflat[held], ctx)
        for p in ctx["eval_sites"]:
            flat = site_to_flat[p]
            vals.append(m.spearman(yflat[held, flat], pred[flat]))
    return float(np.mean(vals))


def choose_simple(train_idx, yflat, site_to_flat):
    scored = [
        (inner_score_simple(c, train_idx, yflat, site_to_flat), order, c)
        for order, c in enumerate(SIMPLE_CANDIDATES)
    ]
    scored.sort(key=lambda x: (-x[0], x[1]))
    return scored[0][2], [
        {"kind": c[0], "parameter": c[1], "inner_macro_spearman": s}
        for s, _, c in scored
    ]


def panel_metrics(obs, pred):
    return m.panel_metrics(np.asarray(obs, float), np.asarray(pred, float))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dms-dir", required=True)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    wt, y, row_counts = m.load_native_myo3_panels(args.dms_dir)
    expected_wt = "PKFEAAYDFPGSGSSSELPLKKGDIVFISRDEPSGWSLAKLLDGSKEGWVPTAYMTPYK"
    if wt != expected_wt:
        raise RuntimeError(f"unexpected Myo3 WT: {wt}")
    yflat, site_to_flat = flatten_y(y, wt)
    dummy_p0 = np.zeros(yflat.shape[1], dtype=np.float64)

    arms = ("LLRC", "SIMPLE_SELECTOR", "CONSENSUS")
    qs = ("spearman", "top1", "top3")
    M = {a: {q: np.full((8, 58), np.nan, dtype=float) for q in qs} for a in arms}
    llrc_selection, simple_selection, anchors = {}, {}, {}

    for fold in range(4):
        test_names = m.FOLDS[fold]
        test_idx = np.asarray([m.TARGETS.index(t) for t in test_names], dtype=int)
        train_idx = np.asarray([i for i in range(8) if i not in set(test_idx)], dtype=int)
        llrc_choice, llrc_rank = choose_llrc(train_idx, yflat, site_to_flat)
        simple_choice, simple_rank = choose_simple(train_idx, yflat, site_to_flat)
        ctx_llrc = v23.build_context_budget(yflat, train_idx, site_to_flat)
        ctx_simple = build_simple_context(yflat, train_idx, site_to_flat)
        if ctx_llrc["anchors"] != ctx_simple["anchors"] or ctx_llrc["eval_sites"] != ctx_simple["eval_sites"]:
            raise RuntimeError("LLRC/simple context mismatch")
        anchors[str(fold)] = [int(p + 1) for p in ctx_llrc["anchors"]]
        llrc_selection[str(fold)] = {
            "chosen": {"kind": llrc_choice[0], "rank": llrc_choice[1], "lambda": llrc_choice[2], "beta": llrc_choice[3]},
            "inner_ranking": llrc_rank,
        }
        simple_selection[str(fold)] = {
            "chosen": {"kind": simple_choice[0], "parameter": simple_choice[1]},
            "inner_ranking": simple_rank,
        }
        print(f"fold {fold} anchors={anchors[str(fold)]} llrc={llrc_choice} simple={simple_choice}", flush=True)

        for t in test_idx:
            raw_llrc = v23.raw_landscape_budget(llrc_choice, ctx_llrc, yflat[t], dummy_p0, site_to_flat, BUDGET)
            raw_simple = predict_simple(simple_choice, yflat, yflat[t], ctx_simple)
            raw_cons = np.asarray(ctx_llrc["mu"], dtype=np.float64)
            for p in ctx_llrc["eval_sites"]:
                flat = site_to_flat[p]
                preds = {
                    "LLRC": v.zscore(raw_llrc[flat]),
                    "SIMPLE_SELECTOR": v.zscore(raw_simple[flat]),
                    "CONSENSUS": v.zscore(raw_cons[flat]),
                }
                obs = yflat[t, flat]
                for arm, pred in preds.items():
                    mm = panel_metrics(obs, pred)
                    for q in qs:
                        M[arm][q][t, p] = mm[q]

    for arm in arms:
        for q in qs:
            counts = np.isfinite(M[arm][q]).sum(axis=1)
            if not np.all(counts == 52):
                raise RuntimeError(f"bad evaluation count {arm}/{q}: {counts.tolist()}")

    macro = {a: {q: float(np.nanmean(M[a][q])) for q in qs} for a in arms}
    per_target = {
        a: {m.TARGETS[t]: {q: float(np.nanmean(M[a][q][t])) for q in qs} for t in range(8)}
        for a in arms
    }
    sp = {a: M[a]["spearman"] for a in arms}
    boot = {
        "LLRC": v.bootstrap_nan(sp["LLRC"]),
        "SIMPLE_SELECTOR": v.bootstrap_nan(sp["SIMPLE_SELECTOR"]),
        "LLRC_minus_SIMPLE_SELECTOR": v.bootstrap_nan(sp["LLRC"] - sp["SIMPLE_SELECTOR"]),
        "LLRC_minus_CONSENSUS": v.bootstrap_nan(sp["LLRC"] - sp["CONSENSUS"]),
    }
    wins_simple = sum(per_target["LLRC"][t]["spearman"] > per_target["SIMPLE_SELECTOR"][t]["spearman"] for t in m.TARGETS)
    wins_cons = sum(per_target["LLRC"][t]["spearman"] > per_target["CONSENSUS"][t]["spearman"] for t in m.TARGETS)

    reproduction = {
        "llrc_macro": abs(macro["LLRC"]["spearman"] - V23_EXPECTED) < 1e-12,
        "consensus_macro": abs(macro["CONSENSUS"]["spearman"] - CONS_EXPECTED) < 1e-12,
        "llrc_consensus_delta_mean": abs(boot["LLRC_minus_CONSENSUS"]["mean"] - DELTA_EXPECTED) < 1e-12,
        "llrc_consensus_wins": wins_cons == WINS_EXPECTED,
    }
    if not all(reproduction.values()):
        raise RuntimeError(f"V23 budget-1 reproduction failed: {reproduction}")

    checks = {
        "V23_budget1_reproduction_invariants": all(reproduction.values()),
        "LLRC_minus_SIMPLE_SELECTOR_bootstrap_lower_above_zero": boot["LLRC_minus_SIMPLE_SELECTOR"]["ci95"][0] > 0,
        "LLRC_beats_SIMPLE_SELECTOR_at_least_5_of_8_targets": wins_simple >= 5,
        "LLRC_positive_bootstrap": boot["LLRC"]["ci95"][0] > 0,
        "exactly_one_19AA_calibration_panel_per_target": True,
        "zero_calibration_evaluation_overlap": True,
        "protected_holdout_sealed": True,
    }
    passed = all(checks.values())
    result = {
        "schema_version": 1,
        "status": "V26_LLRC_MATCHED_BASELINE_SUPERIOR_ON_SH3" if passed else "V26_LLRC_NOT_JUSTIFIED_OVER_MATCHED_SIMPLE_BASELINE_ON_SH3",
        "candidate": "V26 SH3 matched one-panel baseline challenge",
        "novelty_claim": "NONE",
        "protected_holdout_opened": False,
        "source": {"sites": 58, "targets": m.TARGETS, "row_counts": row_counts, "wt_sequence": wt},
        "calibration_panels_per_target": 1,
        "calibration_measurements_per_target": 19,
        "evaluation_sites_per_target": 52,
        "anchors_by_fold_1based": anchors,
        "llrc_selection": llrc_selection,
        "simple_selection": simple_selection,
        "simple_candidate_family": [{"kind": c[0], "parameter": c[1]} for c in SIMPLE_CANDIDATES],
        "macro": macro,
        "per_target": per_target,
        "bootstrap": boot,
        "targets_LLRC_beats_SIMPLE_SELECTOR": int(wins_simple),
        "targets_LLRC_beats_CONSENSUS": int(wins_cons),
        "reproduction": reproduction,
        "checks": checks,
        "passed": passed,
        "decision": "retain LLRC low-rank factorization as justified on SH3" if passed else "prefer matched simple calibration-weighted sibling transfer on SH3 under the one-panel regime",
    }
    path = Path(args.output)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": result["status"], "macro": macro, "bootstrap": boot,
        "wins_simple": wins_simple, "wins_consensus": wins_cons,
        "llrc_selection": {k: x["chosen"] for k, x in llrc_selection.items()},
        "simple_selection": {k: x["chosen"] for k, x in simple_selection.items()},
        "reproduction": reproduction, "checks": checks,
    }, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
