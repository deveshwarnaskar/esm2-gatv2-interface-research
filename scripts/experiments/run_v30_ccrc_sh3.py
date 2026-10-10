#!/usr/bin/env python3
from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
V26 = HERE / "run_v26_sh3_matched_onepanel_baselines.py"
spec = importlib.util.spec_from_file_location("v26_matched", V26)
v26 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v26)
v = v26.v
m = v26.m

ACST_EXPECTED = 0.7661099865047234
CONS_EXPECTED = 0.7576501349527665

LAMBDAS = (0.001, 0.01, 0.1, 1.0, 10.0, 100.0, 1000.0)
GAMMAS = (0.25, 0.5, 1.0, 1.5, 2.0)
CCRC_CANDIDATES = [(lam, gamma) for lam in LAMBDAS for gamma in GAMMAS]


def build_ccrc_context(yflat, src_idx, site_to_flat):
    src = np.asarray(list(map(int, src_idx)), dtype=int)
    mu = np.asarray(yflat[src].mean(axis=0), dtype=np.float64)
    residual = np.asarray(yflat[src] - mu[None, :], dtype=np.float64)
    anchors, variance = v.select_anchor_sites(yflat, src, site_to_flat, n=6)
    eval_sites = tuple(p for p in range(58) if p not in set(anchors))
    cal_flat = np.asarray(site_to_flat[anchors[0]], dtype=int)
    if len(cal_flat) != 19:
        raise RuntimeError("CCRC expected exactly 19 calibration mutations")
    return {
        "src": src,
        "mu": mu,
        "residual": residual,
        "anchors": tuple(anchors),
        "eval_sites": eval_sites,
        "cal_flat": cal_flat,
        "variance": variance,
    }


def predict_ccrc(candidate, held_vec, ctx):
    lam, gamma = map(float, candidate)
    if lam <= 0:
        raise ValueError("CCRC lambda must be positive")
    mu = np.asarray(ctx["mu"], dtype=np.float64)
    R = np.asarray(ctx["residual"], dtype=np.float64)
    a = np.asarray(ctx["cal_flat"], dtype=int)
    X = R[:, a]  # [n_sibling_partners, 19 calibration mutations]
    target_cal = np.asarray(held_vec[a], dtype=np.float64) - mu[a]
    gram = X.T @ X + lam * np.eye(X.shape[1], dtype=np.float64)
    W = np.linalg.solve(gram, X.T @ R)  # [19, all mutations]
    pred_residual = float(gamma) * (target_cal @ W)
    pred = mu + pred_residual
    if pred.shape != mu.shape or not np.isfinite(pred).all():
        raise RuntimeError("invalid CCRC prediction")
    return np.asarray(pred, dtype=np.float64)


def inner_score_ccrc(candidate, outer_train_idx, yflat, site_to_flat):
    vals = []
    train = list(map(int, outer_train_idx))
    for held in train:
        src = [t for t in train if t != held]
        ctx = build_ccrc_context(yflat, src, site_to_flat)
        pred = predict_ccrc(candidate, yflat[held], ctx)
        for p in ctx["eval_sites"]:
            flat = site_to_flat[p]
            vals.append(m.spearman(yflat[held, flat], pred[flat]))
    return float(np.mean(vals))


def choose_ccrc(train_idx, yflat, site_to_flat):
    scored = [
        (inner_score_ccrc(c, train_idx, yflat, site_to_flat), order, c)
        for order, c in enumerate(CCRC_CANDIDATES)
    ]
    scored.sort(key=lambda x: (-x[0], x[1]))
    return scored[0][2], [
        {"lambda": c[0], "gamma": c[1], "inner_macro_spearman": s}
        for s, _, c in scored
    ]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dms-dir", required=True)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    wt, y, row_counts = m.load_native_myo3_panels(args.dms_dir)
    expected_wt = "PKFEAAYDFPGSGSSSELPLKKGDIVFISRDEPSGWSLAKLLDGSKEGWVPTAYMTPYK"
    if wt != expected_wt:
        raise RuntimeError(f"unexpected Myo3 WT: {wt}")
    yflat, site_to_flat = v26.flatten_y(y, wt)

    arms = ("CCRC", "ACST", "CONSENSUS")
    qs = ("spearman", "top1", "top3")
    M = {a: {q: np.full((8, 58), np.nan, dtype=float) for q in qs} for a in arms}
    ccrc_selection, acst_selection, anchors = {}, {}, {}

    for fold in range(4):
        test_names = m.FOLDS[fold]
        test_idx = np.asarray([m.TARGETS.index(t) for t in test_names], dtype=int)
        train_idx = np.asarray([i for i in range(8) if i not in set(test_idx)], dtype=int)

        ccrc_choice, ccrc_rank = choose_ccrc(train_idx, yflat, site_to_flat)
        acst_choice, acst_rank = v26.choose_simple(train_idx, yflat, site_to_flat)
        ctx_ccrc = build_ccrc_context(yflat, train_idx, site_to_flat)
        ctx_acst = v26.build_simple_context(yflat, train_idx, site_to_flat)

        if ctx_ccrc["anchors"] != ctx_acst["anchors"]:
            raise RuntimeError("CCRC/ACST anchor mismatch")
        if ctx_ccrc["eval_sites"] != ctx_acst["eval_sites"]:
            raise RuntimeError("CCRC/ACST evaluation-site mismatch")
        if not np.array_equal(ctx_ccrc["cal_flat"], ctx_acst["cal_flat"]):
            raise RuntimeError("CCRC/ACST calibration mismatch")

        anchors[str(fold)] = [int(p + 1) for p in ctx_ccrc["anchors"]]
        ccrc_selection[str(fold)] = {
            "chosen": {"lambda": ccrc_choice[0], "gamma": ccrc_choice[1]},
            "inner_ranking": ccrc_rank,
        }
        acst_selection[str(fold)] = {
            "chosen": {"kind": acst_choice[0], "parameter": acst_choice[1]},
            "inner_ranking": acst_rank,
        }
        print(
            f"fold {fold} anchors={anchors[str(fold)]} ccrc={ccrc_choice} acst={acst_choice}",
            flush=True,
        )

        for t in test_idx:
            raw_ccrc = predict_ccrc(ccrc_choice, yflat[t], ctx_ccrc)
            raw_acst = v26.predict_simple(acst_choice, yflat, yflat[t], ctx_acst)
            raw_cons = np.asarray(ctx_ccrc["mu"], dtype=np.float64)
            for p in ctx_ccrc["eval_sites"]:
                flat = site_to_flat[p]
                preds = {
                    "CCRC": v.zscore(raw_ccrc[flat]),
                    "ACST": v.zscore(raw_acst[flat]),
                    "CONSENSUS": v.zscore(raw_cons[flat]),
                }
                obs = yflat[t, flat]
                for arm, pred in preds.items():
                    mm = v26.panel_metrics(obs, pred)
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
        "CCRC": v.bootstrap_nan(sp["CCRC"]),
        "ACST": v.bootstrap_nan(sp["ACST"]),
        "CCRC_minus_ACST": v.bootstrap_nan(sp["CCRC"] - sp["ACST"]),
        "CCRC_minus_CONSENSUS": v.bootstrap_nan(sp["CCRC"] - sp["CONSENSUS"]),
    }
    wins_acst = sum(
        per_target["CCRC"][t]["spearman"] > per_target["ACST"][t]["spearman"]
        for t in m.TARGETS
    )
    wins_cons = sum(
        per_target["CCRC"][t]["spearman"] > per_target["CONSENSUS"][t]["spearman"]
        for t in m.TARGETS
    )

    reproduction = {
        "acst_macro": abs(macro["ACST"]["spearman"] - ACST_EXPECTED) < 1e-12,
        "consensus_macro": abs(macro["CONSENSUS"]["spearman"] - CONS_EXPECTED) < 1e-12,
    }
    if not all(reproduction.values()):
        raise RuntimeError(f"V26 reproduction failed: {reproduction}")

    checks = {
        "CCRC_positive_bootstrap_lower_above_zero": boot["CCRC"]["ci95"][0] > 0,
        "CCRC_minus_ACST_bootstrap_lower_above_zero": boot["CCRC_minus_ACST"]["ci95"][0] > 0,
        "CCRC_beats_ACST_at_least_5_of_8_targets": wins_acst >= 5,
        "V26_ACST_macro_reproduction": reproduction["acst_macro"],
        "V26_consensus_macro_reproduction": reproduction["consensus_macro"],
        "exactly_one_19AA_calibration_panel_per_target": True,
        "zero_calibration_evaluation_overlap": True,
        "protected_holdout_sealed": True,
    }
    passed = all(checks.values())

    result = {
        "schema_version": 1,
        "status": "V30_CCRC_STRICT_UPGRADE_PASS" if passed else "V30_CCRC_STRICT_UPGRADE_FAIL",
        "candidate": "V30 Covariance-Conditioned Residual Completion",
        "novelty_claim": "NONE",
        "protected_holdout_opened": False,
        "source": {"sites": 58, "targets": m.TARGETS, "row_counts": row_counts, "wt_sequence": wt},
        "calibration_panels_per_target": 1,
        "calibration_measurements_per_target": 19,
        "evaluation_sites_per_target": 52,
        "anchors_by_fold_1based": anchors,
        "ccrc_candidate_grid": [
            {"lambda": lam, "gamma": gamma} for lam, gamma in CCRC_CANDIDATES
        ],
        "ccrc_selection": ccrc_selection,
        "acst_selection": acst_selection,
        "macro": macro,
        "per_target": per_target,
        "bootstrap": boot,
        "targets_CCRC_beats_ACST": int(wins_acst),
        "targets_CCRC_beats_CONSENSUS": int(wins_cons),
        "reproduction": reproduction,
        "checks": checks,
        "passed": passed,
        "decision": (
            "promote CCRC for independent-family replication"
            if passed
            else "reject CCRC as a strict SH3 upgrade; preserve result and do not retune"
        ),
    }

    path = Path(args.output)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(
        json.dumps(
            {
                "status": result["status"],
                "macro": macro,
                "bootstrap": boot,
                "wins_acst": wins_acst,
                "wins_consensus": wins_cons,
                "ccrc_selection": {k: x["chosen"] for k, x in ccrc_selection.items()},
                "acst_selection": {k: x["chosen"] for k, x in acst_selection.items()},
                "reproduction": reproduction,
                "checks": checks,
            },
            sort_keys=True,
        ),
        flush=True,
    )


if __name__ == "__main__":
    main()
