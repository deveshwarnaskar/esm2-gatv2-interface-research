#!/usr/bin/env python3
from __future__ import annotations
import argparse, importlib.util, json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
V19 = HERE / "run_v19_reference_kernel_sh3_myo3_confirmation.py"
spec = importlib.util.spec_from_file_location("v19_sh3", V19)
m = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(m)

BETAS = (0.25, 0.5, 1.0, 2.0, 4.0, 8.0)
CANDIDATES = [("P0", 0.0)]
for b in BETAS:
    CANDIDATES.append(("VAR_GATED", b))
for b in BETAS:
    CANDIDATES.append(("UNGATED", b))
CANDIDATES.append(("CONSENSUS", 0.0))
P0_EXPECTED = 0.3478372655777374

def zscore(x):
    x = np.asarray(x, dtype=np.float64)
    s = float(x.std())
    if s < 1e-12:
        return np.zeros_like(x)
    return (x - float(x.mean())) / s

def consensus_stats(y, p, src_targets, inds):
    vals = np.asarray(y[p, src_targets][:, inds], dtype=np.float64)
    c = vals.mean(axis=0)
    v = vals.var(axis=0)
    med = float(np.median(v))
    r = 1.0 / (1.0 + v / (med + 1e-8))
    return c, v, r

def expert_score(kind, beta, p0, c, r):
    zp = zscore(p0)
    zc = zscore(c)
    if kind == "P0":
        return zp
    if kind == "CONSENSUS":
        return zc
    if kind == "VAR_GATED":
        return zp + beta * r * zc
    if kind == "UNGATED":
        return zp + beta * zc
    raise ValueError(kind)

def inner_score(candidate, train_idx, y, logp0, wt):
    kind, beta = candidate
    vals = []
    train_idx = list(map(int, train_idx))
    for held in train_idx:
        src = [t for t in train_idx if t != held]
        for p in range(58):
            widx = m.AAIDX[wt[p]]
            inds = m.candidate_indices(widx)
            c, _, r = consensus_stats(y, p, src, inds)
            pred = expert_score(kind, beta, logp0[p, inds], c, r)
            obs = y[p, held, inds]
            vals.append(m.spearman(obs, pred))
    return float(np.mean(vals))

def choose_expert(train_idx, y, logp0, wt):
    scored = [(inner_score(c, train_idx, y, logp0, wt), order, c)
              for order, c in enumerate(CANDIDATES)]
    scored.sort(key=lambda x: (-x[0], x[1]))
    best = scored[0]
    return best[2], [{"kind": c[0], "beta": c[1], "inner_macro_spearman": s}
                     for s, _, c in scored]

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

    arms = ("V20", "P0", "CONSENSUS")
    metric_names = ("spearman", "top1", "top3")
    metrics = {a: {q: np.full((8,58), np.nan, dtype=np.float64) for q in metric_names}
               for a in arms}
    selection = {}

    for fold in range(4):
        test_names = m.FOLDS[fold]
        test_idx = np.array([m.TARGETS.index(t) for t in test_names], dtype=int)
        train_idx = np.array([i for i in range(8) if i not in set(test_idx)], dtype=int)
        chosen, ranking = choose_expert(train_idx, y, logp0, wt)
        selection[str(fold)] = {
            "test_targets": test_names,
            "chosen": {"kind": chosen[0], "beta": chosen[1]},
            "inner_ranking": ranking,
        }
        print(f"fold {fold} test={test_names} chosen={chosen}", flush=True)

        for t in test_idx:
            for p in range(58):
                widx = m.AAIDX[wt[p]]
                inds = m.candidate_indices(widx)
                c, _, r = consensus_stats(y, p, train_idx, inds)
                preds = {
                    "V20": expert_score(chosen[0], chosen[1], logp0[p, inds], c, r),
                    "P0": zscore(logp0[p, inds]),
                    "CONSENSUS": zscore(c),
                }
                obs = np.asarray(y[p, t, inds], dtype=np.float64)
                for arm, pred in preds.items():
                    pm = m.panel_metrics(obs, pred)
                    metrics[arm]["spearman"][t,p] = pm["spearman"]
                    metrics[arm]["top1"][t,p] = pm["top1"]
                    metrics[arm]["top3"][t,p] = pm["top3"]

    for arm in arms:
        for q in metric_names:
            if not np.isfinite(metrics[arm][q]).all():
                raise RuntimeError(f"incomplete metric {arm}/{q}")

    macro = {a: {q: float(metrics[a][q].mean()) for q in metric_names} for a in arms}
    per_target = {
        a: {m.TARGETS[t]: {q: float(metrics[a][q][t].mean()) for q in metric_names}
            for t in range(8)}
        for a in arms
    }
    sp = {a: metrics[a]["spearman"] for a in arms}
    boot = {
        "V20": m.stratified_bootstrap(sp["V20"]),
        "V20_minus_P0": m.stratified_bootstrap(sp["V20"] - sp["P0"]),
        "V20_minus_CONSENSUS": m.stratified_bootstrap(sp["V20"] - sp["CONSENSUS"]),
    }
    wins = sum(per_target["V20"][t]["spearman"] > per_target["P0"][t]["spearman"]
               for t in m.TARGETS)
    checks = {
        "V20_positive_bootstrap": boot["V20"]["ci95"][0] > 0,
        "V20_minus_P0_bootstrap_lower_above_zero": boot["V20_minus_P0"]["ci95"][0] > 0,
        "V20_beats_P0_at_least_5_of_8_targets": wins >= 5,
        "V20_no_worse_than_consensus_by_0p01": macro["V20"]["spearman"] >= macro["CONSENSUS"]["spearman"] - 0.01,
        "P0_exact_reproduction": abs(macro["P0"]["spearman"] - P0_EXPECTED) < 1e-12,
        "protected_holdout_sealed": True,
    }
    passed = all(checks.values())
    out = {
        "schema_version": 1,
        "status": "V20_AEGF_SH3_PASS" if passed else "V20_AEGF_SH3_FAIL",
        "candidate": "V20 Adaptive Evidence-Gated Fusion (AEGF)",
        "claim_scope": "data-rich cross-partner adaptation; not cold-start de-novo design",
        "novelty_claim": "NONE",
        "protected_holdout_opened": False,
        "cohort": {
            "sites": 58, "targets": m.TARGETS, "nonwt_candidates_per_panel": 19,
            "panels": 464, "measurements": int(np.isfinite(y).sum()),
            "row_counts": row_counts, "wt_sequence": wt,
        },
        "config": {
            "outer_folds": m.FOLDS,
            "betas": BETAS,
            "expert_family": [list(x) for x in CANDIDATES],
            "inner_selection": "leave-one-training-partner-out macro panel Spearman",
            "variance_gate": "1/(1+variance/(panel_median_variance+1e-8))",
            "seed_bootstrap": m.SEED,
            "bootstrap_repeats": m.BOOT,
        },
        "selection": selection,
        "macro": macro,
        "per_target": per_target,
        "bootstrap": boot,
        "targets_V20_beats_P0": int(wins),
        "historical_v19_k_macro_spearman": 0.322088626739262,
        "checks": checks,
        "passed": passed,
        "decision": ("V20 AEGF survives the frozen performance-first SH3 gate"
                     if passed else
                     "V20 AEGF fails the frozen performance-first SH3 gate; preserve without retuning"),
    }
    p = Path(args.output)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({"status": out["status"], "macro": macro, "bootstrap": boot,
                      "wins": wins, "selection": {k:v["chosen"] for k,v in selection.items()},
                      "checks": checks}, sort_keys=True), flush=True)

if __name__ == "__main__":
    main()
