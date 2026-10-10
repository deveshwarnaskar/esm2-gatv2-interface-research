#!/usr/bin/env python3
from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
V19 = HERE / "run_v19_reference_kernel_sh3_myo3_confirmation.py"
spec = importlib.util.spec_from_file_location("v19_sh3", V19)
m = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(m)

RANKS = (1, 2, 3, 4, 5)
LAMBDAS = (0.0, 0.01, 0.1, 1.0, 10.0)
BETAS = (0.0, 0.25, 0.5)
ANCHOR_SITES = 6

CANDIDATES = [("CONSENSUS", 0, 0.0, 0.0)]
for r in RANKS:
    for lam in LAMBDAS:
        for beta in BETAS:
            CANDIDATES.append(("LLRC", r, lam, beta))
CANDIDATES.append(("P0", 0, 0.0, 0.0))


def zscore(x):
    x = np.asarray(x, dtype=np.float64)
    s = float(x.std())
    if s < 1e-12:
        return np.zeros_like(x)
    return (x - float(x.mean())) / s


def build_layout(wt):
    layout = []
    site_to_flat = []
    for p in range(58):
        widx = m.AAIDX[wt[p]]
        inds = m.candidate_indices(widx)
        flat = []
        for a in inds:
            flat.append(len(layout))
            layout.append((p, a))
        site_to_flat.append(np.asarray(flat, dtype=int))
    if len(layout) != 58 * 19:
        raise RuntimeError("bad mutation layout")
    return layout, site_to_flat


def flatten_landscapes(y, logp0, wt):
    layout, site_to_flat = build_layout(wt)
    yf = np.empty((8, len(layout)), dtype=np.float64)
    pf = np.empty(len(layout), dtype=np.float64)
    for j, (p, a) in enumerate(layout):
        yf[:, j] = y[p, :, a]
        pf[j] = logp0[p, a]
    if not np.isfinite(yf).all() or not np.isfinite(pf).all():
        raise RuntimeError("nonfinite flattened landscapes")
    return yf, pf, layout, site_to_flat


def select_anchor_sites(yflat, src_idx, site_to_flat, n=ANCHOR_SITES):
    src = np.asarray(list(map(int, src_idx)), dtype=int)
    scores = []
    for p, flat in enumerate(site_to_flat):
        vals = yflat[src][:, flat]
        scores.append(float(np.var(vals, axis=0).mean()))
    order = sorted(range(58), key=lambda p: (-scores[p], p))
    return tuple(order[:n]), np.asarray(scores, dtype=np.float64)


def build_context(yflat, src_idx, site_to_flat):
    src = np.asarray(list(map(int, src_idx)), dtype=int)
    mu = yflat[src].mean(axis=0)
    residual = yflat[src] - mu[None, :]
    _, singular, vt = np.linalg.svd(residual, full_matrices=False)
    anchors, site_variance = select_anchor_sites(yflat, src, site_to_flat)
    anchor_flat = np.concatenate([site_to_flat[p] for p in anchors]).astype(int)
    eval_sites = tuple(p for p in range(58) if p not in set(anchors))
    return {
        "src": src,
        "mu": mu,
        "singular": singular,
        "vt": vt,
        "anchors": anchors,
        "anchor_flat": anchor_flat,
        "eval_sites": eval_sites,
        "site_variance": site_variance,
    }


def llrc_landscape(ctx, held_vec, rank, lam):
    mu = ctx["mu"]
    r = min(int(rank), int(ctx["vt"].shape[0]))
    basis = np.asarray(ctx["vt"][:r], dtype=np.float64)
    a = np.asarray(ctx["anchor_flat"], dtype=int)
    ba = basis[:, a]
    target_resid = np.asarray(held_vec, dtype=np.float64)[a] - mu[a]
    if float(lam) == 0.0:
        coeff = np.linalg.lstsq(ba.T, target_resid, rcond=None)[0]
    else:
        gram = ba @ ba.T + float(lam) * np.eye(r)
        coeff = np.linalg.solve(gram, ba @ target_resid)
    return mu + coeff @ basis


def raw_landscape(candidate, ctx, held_vec, p0flat):
    kind, rank, lam, _ = candidate
    if kind == "CONSENSUS":
        return np.asarray(ctx["mu"], dtype=np.float64)
    if kind == "P0":
        return np.asarray(p0flat, dtype=np.float64)
    return llrc_landscape(ctx, held_vec, rank, lam)


def panel_prediction(candidate, raw, p0flat, flat):
    kind, _, _, beta = candidate
    if kind == "P0":
        return zscore(p0flat[flat])
    z = zscore(raw[flat])
    if kind == "CONSENSUS":
        return z
    return z + float(beta) * zscore(p0flat[flat])


def inner_score(candidate, outer_train_idx, yflat, p0flat, site_to_flat):
    vals = []
    train = list(map(int, outer_train_idx))
    for held in train:
        src = [t for t in train if t != held]
        ctx = build_context(yflat, src, site_to_flat)
        raw = raw_landscape(candidate, ctx, yflat[held], p0flat)
        for p in ctx["eval_sites"]:
            flat = site_to_flat[p]
            pred = panel_prediction(candidate, raw, p0flat, flat)
            obs = yflat[held, flat]
            vals.append(m.spearman(obs, pred))
    return float(np.mean(vals))


def choose_candidate(train_idx, yflat, p0flat, site_to_flat):
    scored = [(inner_score(c, train_idx, yflat, p0flat, site_to_flat), order, c)
              for order, c in enumerate(CANDIDATES)]
    scored.sort(key=lambda x: (-x[0], x[1]))
    best = scored[0]
    ranking = [
        {"kind": c[0], "rank": c[1], "lambda": c[2], "beta": c[3], "inner_macro_spearman": s}
        for s, _, c in scored
    ]
    return best[2], ranking


def full20_distribution(pred19, widx, inds):
    score = np.zeros(20, dtype=np.float64)
    score[np.asarray(inds, dtype=int)] = np.asarray(pred19, dtype=np.float64)
    score[int(widx)] = 0.0
    score -= float(score.max())
    prob = np.exp(score)
    prob /= prob.sum()
    return prob


def bootstrap_nan(arr, repeats=m.BOOT, seed=m.SEED):
    arr = np.asarray(arr, dtype=np.float64)
    if arr.shape != (8, 58):
        raise ValueError(f"expected [8,58], got {arr.shape}")
    rows = [row[np.isfinite(row)] for row in arr]
    if any(len(row) != 52 for row in rows):
        raise ValueError(f"expected 52 evaluation sites per target, got {[len(x) for x in rows]}")
    rg = np.random.default_rng(seed)
    vals = np.empty(repeats, dtype=np.float64)
    for b in range(repeats):
        vals[b] = np.mean([row[rg.integers(0, len(row), size=len(row))].mean() for row in rows])
    lo, hi = np.quantile(vals, [0.025, 0.975])
    return {
        "mean": float(np.mean([row.mean() for row in rows])),
        "ci95": [float(lo), float(hi)],
        "repeats": int(repeats),
        "seed": int(seed),
    }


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
    expected_wt = "PKFEAAYDFPGSGSSSELPLKKGDIVFISRDEPSGWSLAKLLDGSKEGWVPTAYMTPYK"
    if wt != expected_wt:
        raise RuntimeError(f"unexpected Myo3 WT: {wt}")
    logp0 = m.load_p0(args.proteinmpnn_npz, wt)
    yflat, p0flat, layout, site_to_flat = flatten_landscapes(y, logp0, wt)

    arms = ("V22", "CONSENSUS", "P0")
    metric_names = ("spearman", "top1", "top3")
    metrics = {a: {q: np.full((8, 58), np.nan, dtype=np.float64) for q in metric_names}
               for a in arms}
    selection = {}
    anchors_by_target = {}
    prob_errors = []

    for fold in range(4):
        test_names = m.FOLDS[fold]
        test_idx = np.array([m.TARGETS.index(t) for t in test_names], dtype=int)
        train_idx = np.array([i for i in range(8) if i not in set(test_idx)], dtype=int)
        chosen, ranking = choose_candidate(train_idx, yflat, p0flat, site_to_flat)
        outer_ctx = build_context(yflat, train_idx, site_to_flat)
        selection[str(fold)] = {
            "test_targets": test_names,
            "chosen": {"kind": chosen[0], "rank": chosen[1], "lambda": chosen[2], "beta": chosen[3]},
            "anchors_1based": [int(p + 1) for p in outer_ctx["anchors"]],
            "inner_ranking": ranking,
            "source_singular_values": outer_ctx["singular"].tolist(),
        }
        print(f"fold {fold} test={test_names} anchors={selection[str(fold)]['anchors_1based']} chosen={chosen}", flush=True)

        for t in test_idx:
            anchors_by_target[m.TARGETS[t]] = [int(p + 1) for p in outer_ctx["anchors"]]
            raw_v22 = raw_landscape(chosen, outer_ctx, yflat[t], p0flat)
            raw_cons = np.asarray(outer_ctx["mu"], dtype=np.float64)
            raw_p0 = np.asarray(p0flat, dtype=np.float64)
            for p in outer_ctx["eval_sites"]:
                flat = site_to_flat[p]
                widx = m.AAIDX[wt[p]]
                inds = m.candidate_indices(widx)
                preds = {
                    "V22": panel_prediction(chosen, raw_v22, p0flat, flat),
                    "CONSENSUS": panel_prediction(("CONSENSUS", 0, 0.0, 0.0), raw_cons, p0flat, flat),
                    "P0": panel_prediction(("P0", 0, 0.0, 0.0), raw_p0, p0flat, flat),
                }
                obs = yflat[t, flat]
                for arm, pred in preds.items():
                    pm = m.panel_metrics(obs, pred)
                    metrics[arm]["spearman"][t, p] = pm["spearman"]
                    metrics[arm]["top1"][t, p] = pm["top1"]
                    metrics[arm]["top3"][t, p] = pm["top3"]
                dist = full20_distribution(preds["V22"], widx, inds)
                prob_errors.append(abs(float(dist.sum()) - 1.0))

    for arm in arms:
        for q in metric_names:
            counts = np.isfinite(metrics[arm][q]).sum(axis=1)
            if not np.all(counts == 52):
                raise RuntimeError(f"bad evaluation count {arm}/{q}: {counts.tolist()}")

    macro = {
        a: {q: float(np.nanmean(metrics[a][q])) for q in metric_names}
        for a in arms
    }
    per_target = {
        a: {
            m.TARGETS[t]: {q: float(np.nanmean(metrics[a][q][t])) for q in metric_names}
            for t in range(8)
        }
        for a in arms
    }
    sp = {a: metrics[a]["spearman"] for a in arms}
    boot = {
        "V22": bootstrap_nan(sp["V22"]),
        "V22_minus_P0": bootstrap_nan(sp["V22"] - sp["P0"]),
        "V22_minus_CONSENSUS": bootstrap_nan(sp["V22"] - sp["CONSENSUS"]),
    }
    wins_p0 = sum(per_target["V22"][t]["spearman"] > per_target["P0"][t]["spearman"] for t in m.TARGETS)
    wins_cons = sum(per_target["V22"][t]["spearman"] > per_target["CONSENSUS"][t]["spearman"] for t in m.TARGETS)

    anchor_counts = {t: len(v) for t, v in anchors_by_target.items()}
    anchor_eval_overlap = False
    for t, target in enumerate(m.TARGETS):
        anchors0 = {p - 1 for p in anchors_by_target[target]}
        eval0 = set(np.where(np.isfinite(metrics["V22"]["spearman"][t]))[0].tolist())
        if anchors0 & eval0:
            anchor_eval_overlap = True
    sanity = {
        "max_distribution_sum_error": float(max(prob_errors)),
        "anchor_counts": anchor_counts,
        "anchor_eval_overlap": bool(anchor_eval_overlap),
    }
    common = {
        "V22_positive_bootstrap": boot["V22"]["ci95"][0] > 0,
        "V22_minus_P0_bootstrap_lower_above_zero": boot["V22_minus_P0"]["ci95"][0] > 0,
        "exactly_6_calibration_sites_per_target": all(v == 6 for v in anchor_counts.values()),
        "zero_calibration_evaluation_overlap": not anchor_eval_overlap,
        "distribution_invariants": sanity["max_distribution_sum_error"] <= 1e-12,
        "protected_holdout_sealed": True,
    }
    strict_checks = {
        **common,
        "V22_minus_CONSENSUS_bootstrap_lower_above_zero": boot["V22_minus_CONSENSUS"]["ci95"][0] > 0,
        "V22_beats_consensus_at_least_5_of_8_targets": wins_cons >= 5,
    }
    useful_checks = {
        **common,
        "V22_no_worse_than_consensus_by_0p01": macro["V22"]["spearman"] >= macro["CONSENSUS"]["spearman"] - 0.01,
    }
    strict = all(strict_checks.values())
    useful = all(useful_checks.values())
    if strict:
        status = "V22_LLRC_SH3_STRICT_UPGRADE"
        decision = "V22 strictly improves on same-site consensus with 6-site held-out-target calibration"
    elif useful:
        status = "V22_LLRC_SH3_USEFUL_SURVIVAL"
        decision = "V22 survives low-shot calibration gate but is not a statistically strict consensus upgrade"
    else:
        status = "V22_LLRC_SH3_FAIL"
        decision = "V22 fails frozen low-shot calibration gate; preserve without retuning these outer scores"

    out = {
        "schema_version": 1,
        "status": status,
        "candidate": "V22 Low-Shot Latent Residual Calibration (LLRC)",
        "claim_scope": "6-site low-shot held-out-partner adaptation; not cold-start de-novo design",
        "novelty_claim": "NONE",
        "protected_holdout_opened": False,
        "cohort": {
            "sites_total": 58,
            "calibration_sites_per_target": 6,
            "evaluation_sites_per_target": 52,
            "calibration_measurements_per_target": 6 * 19,
            "full_measurements_per_target": 58 * 19,
            "calibration_fraction": float(6 / 58),
            "targets": m.TARGETS,
            "row_counts": row_counts,
            "wt_sequence": wt,
        },
        "config": {
            "outer_folds": m.FOLDS,
            "ranks": RANKS,
            "lambdas": LAMBDAS,
            "betas": BETAS,
            "candidate_count": len(CANDIDATES),
            "anchor_selection": "top 6 sites by source-partner mean mutation variance; ties lower site index",
            "inner_selection": "leave-one-training-partner-out macro Spearman on each pseudo-held target's 52 non-anchor sites",
            "bootstrap_repeats": m.BOOT,
            "bootstrap_seed": m.SEED,
        },
        "selection": selection,
        "anchors_by_target": anchors_by_target,
        "macro": macro,
        "per_target": per_target,
        "bootstrap": boot,
        "targets_V22_beats_P0": int(wins_p0),
        "targets_V22_beats_CONSENSUS": int(wins_cons),
        "sanity": sanity,
        "strict_checks": strict_checks,
        "useful_checks": useful_checks,
        "strict_upgrade": strict,
        "useful_survival": useful,
        "decision": decision,
    }
    path = Path(args.output)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": status,
        "macro": macro,
        "bootstrap": boot,
        "wins_p0": wins_p0,
        "wins_consensus": wins_cons,
        "selection": {k: v["chosen"] for k, v in selection.items()},
        "anchors": {k: v["anchors_1based"] for k, v in selection.items()},
        "strict_checks": strict_checks,
        "useful_checks": useful_checks,
    }, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
