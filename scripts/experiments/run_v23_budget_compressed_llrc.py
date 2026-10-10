#!/usr/bin/env python3
from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
V22 = HERE / "run_v22_lowshot_latent_residual_calibration.py"
spec = importlib.util.spec_from_file_location("v22_llrc", V22)
v = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v)
m = v.m

BUDGETS = (1, 2, 3, 4, 5, 6)
MAX_ANCHORS = 6
V22_EXPECTED = 0.7709471997300944
CONS_EXPECTED = 0.7576501349527665
P0_EXPECTED = 0.3668775303643725
NEAR_TOL = 0.005


def build_context_budget(yflat, src_idx, site_to_flat):
    src = np.asarray(list(map(int, src_idx)), dtype=int)
    mu = yflat[src].mean(axis=0)
    residual = yflat[src] - mu[None, :]
    _, singular, vt = np.linalg.svd(residual, full_matrices=False)
    anchors, site_variance = v.select_anchor_sites(yflat, src, site_to_flat, n=MAX_ANCHORS)
    eval_sites = tuple(p for p in range(58) if p not in set(anchors))
    return {
        "src": src,
        "mu": mu,
        "singular": singular,
        "vt": vt,
        "anchors": tuple(anchors),
        "eval_sites": eval_sites,
        "site_variance": site_variance,
    }


def llrc_landscape_budget(ctx, held_vec, site_to_flat, rank, lam, budget):
    r = min(int(rank), int(ctx["vt"].shape[0]))
    basis = np.asarray(ctx["vt"][:r], dtype=np.float64)
    used_sites = tuple(ctx["anchors"][:int(budget)])
    a = np.concatenate([site_to_flat[p] for p in used_sites]).astype(int)
    target_resid = np.asarray(held_vec, dtype=np.float64)[a] - ctx["mu"][a]
    ba = basis[:, a]
    if float(lam) == 0.0:
        coeff = np.linalg.lstsq(ba.T, target_resid, rcond=None)[0]
    else:
        gram = ba @ ba.T + float(lam) * np.eye(r)
        coeff = np.linalg.solve(gram, ba @ target_resid)
    return ctx["mu"] + coeff @ basis


def raw_landscape_budget(candidate, ctx, held_vec, p0flat, site_to_flat, budget):
    kind, rank, lam, _ = candidate
    if kind == "CONSENSUS":
        return np.asarray(ctx["mu"], dtype=np.float64)
    if kind == "P0":
        return np.asarray(p0flat, dtype=np.float64)
    return llrc_landscape_budget(ctx, held_vec, site_to_flat, rank, lam, budget)


def inner_score_budget(candidate, budget, outer_train_idx, yflat, p0flat, site_to_flat):
    vals = []
    train = list(map(int, outer_train_idx))
    for held in train:
        src = [t for t in train if t != held]
        ctx = build_context_budget(yflat, src, site_to_flat)
        raw = raw_landscape_budget(candidate, ctx, yflat[held], p0flat, site_to_flat, budget)
        for p in ctx["eval_sites"]:
            flat = site_to_flat[p]
            pred = v.panel_prediction(candidate, raw, p0flat, flat)
            vals.append(m.spearman(yflat[held, flat], pred))
    return float(np.mean(vals))


def choose_candidate_budget(budget, train_idx, yflat, p0flat, site_to_flat):
    scored = [(inner_score_budget(c, budget, train_idx, yflat, p0flat, site_to_flat), order, c)
              for order, c in enumerate(v.CANDIDATES)]
    scored.sort(key=lambda x: (-x[0], x[1]))
    best = scored[0][2]
    ranking = [
        {"kind": c[0], "rank": c[1], "lambda": c[2], "beta": c[3], "inner_macro_spearman": s}
        for s, _, c in scored
    ]
    return best, ranking


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dms-dir", required=True)
    ap.add_argument("--proteinmpnn-npz", required=True)
    ap.add_argument("--pdb", required=True)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    if m.sha256(args.pdb) != m.PDB_SHA:
        raise RuntimeError("frozen 1RUW PDB hash mismatch")
    wt, y, row_counts = m.load_native_myo3_panels(args.dms_dir)
    logp0 = m.load_p0(args.proteinmpnn_npz, wt)
    yflat, p0flat, _, site_to_flat = v.flatten_landscapes(y, logp0, wt)

    metric_names = ("spearman", "top1", "top3")
    metrics = {
        k: {a: {q: np.full((8,58), np.nan, dtype=np.float64) for q in metric_names}
            for a in ("V23", "CONSENSUS", "P0")}
        for k in BUDGETS
    }
    selections = {str(k): {} for k in BUDGETS}
    anchors = {}
    prob_errors = []

    for fold in range(4):
        test_names = m.FOLDS[fold]
        test_idx = np.array([m.TARGETS.index(t) for t in test_names], dtype=int)
        train_idx = np.array([i for i in range(8) if i not in set(test_idx)], dtype=int)
        outer_ctx = build_context_budget(yflat, train_idx, site_to_flat)
        anchors[str(fold)] = [int(p+1) for p in outer_ctx["anchors"]]
        print(f"fold {fold} test={test_names} anchors={anchors[str(fold)]}", flush=True)

        chosen_by_budget = {}
        for k in BUDGETS:
            chosen, ranking = choose_candidate_budget(k, train_idx, yflat, p0flat, site_to_flat)
            chosen_by_budget[k] = chosen
            selections[str(k)][str(fold)] = {
                "test_targets": test_names,
                "chosen": {"kind": chosen[0], "rank": chosen[1], "lambda": chosen[2], "beta": chosen[3]},
                "anchors_1based": anchors[str(fold)],
                "used_anchor_prefix_1based": anchors[str(fold)][:k],
                "inner_ranking": ranking,
            }
            print(f"  budget {k} chosen={chosen}", flush=True)

        for t in test_idx:
            for k in BUDGETS:
                chosen = chosen_by_budget[k]
                raw_v23 = raw_landscape_budget(chosen, outer_ctx, yflat[t], p0flat, site_to_flat, k)
                raw_cons = np.asarray(outer_ctx["mu"], dtype=np.float64)
                raw_p0 = np.asarray(p0flat, dtype=np.float64)
                for p in outer_ctx["eval_sites"]:
                    flat = site_to_flat[p]
                    widx = m.AAIDX[wt[p]]
                    inds = m.candidate_indices(widx)
                    preds = {
                        "V23": v.panel_prediction(chosen, raw_v23, p0flat, flat),
                        "CONSENSUS": v.panel_prediction(("CONSENSUS",0,0.0,0.0), raw_cons, p0flat, flat),
                        "P0": v.panel_prediction(("P0",0,0.0,0.0), raw_p0, p0flat, flat),
                    }
                    obs = yflat[t, flat]
                    for arm, pred in preds.items():
                        pm = m.panel_metrics(obs, pred)
                        for q in metric_names:
                            metrics[k][arm][q][t,p] = pm[q]
                    dist = v.full20_distribution(preds["V23"], widx, inds)
                    prob_errors.append(abs(float(dist.sum()) - 1.0))

    result_by_budget = {}
    strict_budgets = []
    near_budgets = []
    for k in BUDGETS:
        for arm in ("V23","CONSENSUS","P0"):
            for q in metric_names:
                counts = np.isfinite(metrics[k][arm][q]).sum(axis=1)
                if not np.all(counts == 52):
                    raise RuntimeError(f"budget {k} bad evaluation count {arm}/{q}: {counts.tolist()}")
        macro = {a: {q: float(np.nanmean(metrics[k][a][q])) for q in metric_names}
                 for a in ("V23","CONSENSUS","P0")}
        per_target = {
            a: {m.TARGETS[t]: {q: float(np.nanmean(metrics[k][a][q][t])) for q in metric_names}
                for t in range(8)}
            for a in ("V23","CONSENSUS","P0")
        }
        sp = {a: metrics[k][a]["spearman"] for a in ("V23","CONSENSUS","P0")}
        boot = {
            "V23": v.bootstrap_nan(sp["V23"]),
            "V23_minus_CONSENSUS": v.bootstrap_nan(sp["V23"] - sp["CONSENSUS"]),
            "V23_minus_P0": v.bootstrap_nan(sp["V23"] - sp["P0"]),
        }
        wins_cons = sum(per_target["V23"][t]["spearman"] > per_target["CONSENSUS"][t]["spearman"] for t in m.TARGETS)
        wins_p0 = sum(per_target["V23"][t]["spearman"] > per_target["P0"][t]["spearman"] for t in m.TARGETS)
        checks = {
            "V23_positive_bootstrap": boot["V23"]["ci95"][0] > 0,
            "V23_minus_P0_bootstrap_lower_above_zero": boot["V23_minus_P0"]["ci95"][0] > 0,
            "V23_minus_CONSENSUS_bootstrap_lower_above_zero": boot["V23_minus_CONSENSUS"]["ci95"][0] > 0,
            "V23_beats_consensus_at_least_5_of_8_targets": wins_cons >= 5,
            "exact_budget_panels_per_target": True,
            "zero_calibration_evaluation_overlap": True,
            "distribution_invariants": max(prob_errors) <= 1e-12,
            "protected_holdout_sealed": True,
        }
        strict = all(checks.values())
        near = strict and macro["V23"]["spearman"] >= V22_EXPECTED - NEAR_TOL
        if strict:
            strict_budgets.append(k)
        if near:
            near_budgets.append(k)
        result_by_budget[str(k)] = {
            "measurements_per_target": int(k*19),
            "fraction_full_landscape": float((k*19)/(58*19)),
            "macro": macro,
            "per_target": per_target,
            "bootstrap": boot,
            "wins_consensus": int(wins_cons),
            "wins_p0": int(wins_p0),
            "checks": checks,
            "strict_compression_pass": strict,
            "near_v22": near,
        }

    b6 = result_by_budget["6"]
    invariants = {
        "budget6_reproduces_v22": abs(b6["macro"]["V23"]["spearman"] - V22_EXPECTED) < 1e-12,
        "budget6_reproduces_consensus": abs(b6["macro"]["CONSENSUS"]["spearman"] - CONS_EXPECTED) < 1e-12,
        "budget6_reproduces_p0": abs(b6["macro"]["P0"]["spearman"] - P0_EXPECTED) < 1e-12,
    }
    if not all(invariants.values()):
        raise RuntimeError(f"frozen V22 reproduction invariant failed: {invariants}")

    smallest_strict = min(strict_budgets) if strict_budgets else None
    smallest_near = min(near_budgets) if near_budgets else None
    out = {
        "schema_version": 1,
        "status": "V23_BUDGET_COMPRESSION_PASS" if smallest_strict is not None else "V23_BUDGET_COMPRESSION_FAIL",
        "candidate": "V23 Budget-Compressed LLRC",
        "novelty_claim": "NONE",
        "protected_holdout_opened": False,
        "budgets": list(BUDGETS),
        "max_anchor_sites_excluded_from_all_evaluations": MAX_ANCHORS,
        "anchors_by_fold_1based": anchors,
        "selection": selections,
        "results": result_by_budget,
        "reproduction_invariants": invariants,
        "smallest_strict_budget": smallest_strict,
        "smallest_strict_near_v22_budget": smallest_near,
        "near_v22_tolerance": NEAR_TOL,
        "frozen_v22_macro_spearman": V22_EXPECTED,
        "decision": "report smallest strict-compression and smallest near-V22 budgets; do not retune this study",
        "row_counts": row_counts,
    }
    path = Path(args.output)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": out["status"],
        "smallest_strict_budget": smallest_strict,
        "smallest_strict_near_v22_budget": smallest_near,
        "summary": {k: {
            "spearman": result_by_budget[str(k)]["macro"]["V23"]["spearman"],
            "delta_consensus": result_by_budget[str(k)]["bootstrap"]["V23_minus_CONSENSUS"],
            "wins_consensus": result_by_budget[str(k)]["wins_consensus"],
            "strict": result_by_budget[str(k)]["strict_compression_pass"],
            "near": result_by_budget[str(k)]["near_v22"],
        } for k in BUDGETS},
        "reproduction_invariants": invariants,
    }, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
