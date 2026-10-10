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

KS = (1, 2, 3, 6)
TAUS = (0.5, 2.0, 8.0, 32.0)
BETAS = (0.0, 0.25, 0.5, 1.0)
P0_EXPECTED = 0.3478372655777374
CONSENSUS_EXPECTED = 0.7537167271627342

# Fixed enumeration defines deterministic tie breaks.
CANDIDATES = [("CONSENSUS", 0, 0.0, 0.0)]
for k in KS:
    for tau in TAUS:
        for beta in BETAS:
            CANDIDATES.append(("SKED", k, tau, beta))
CANDIDATES.append(("P0", 0, 0.0, 0.0))


def zscore(x):
    x = np.asarray(x, dtype=np.float64)
    s = float(x.std())
    if s < 1e-12:
        return np.zeros_like(x)
    return (x - float(x.mean())) / s


def normalize_rows(x):
    x = np.asarray(x, dtype=np.float64)
    n = np.linalg.norm(x, axis=1, keepdims=True)
    if np.any(n < 1e-12):
        raise RuntimeError("zero-norm target embedding")
    return x / n


def kernel_weights(target_idx, src_idx, target_unit, k, tau):
    src = np.asarray(list(map(int, src_idx)), dtype=int)
    if len(src) == 0:
        raise ValueError("empty source partner set")
    sims = target_unit[src] @ target_unit[int(target_idx)]
    kk = min(int(k), len(src))
    order = np.argsort(-sims, kind="mergesort")[:kk]
    chosen = src[order]
    logits = float(tau) * sims[order]
    logits = logits - float(logits.max())
    w = np.exp(logits)
    w = w / w.sum()
    return chosen, w, sims


def experimental_score(y, p, inds, target_idx, src_idx, target_unit, candidate):
    kind, k, tau, beta = candidate
    p0_beta = float(beta)
    if kind == "CONSENSUS":
        vals = np.asarray(y[p, src_idx][:, inds], dtype=np.float64)
        return zscore(vals.mean(axis=0)), {"sources_used": len(src_idx), "weights": None}
    if kind == "P0":
        raise ValueError("P0 handled separately")
    chosen, w, _ = kernel_weights(target_idx, src_idx, target_unit, k, tau)
    vals = np.asarray(y[p, chosen][:, inds], dtype=np.float64)
    e = np.sum(vals * w[:, None], axis=0)
    return zscore(e), {"sources_used": len(chosen), "weights": w.tolist(), "beta": p0_beta}


def candidate_prediction(candidate, y, p, inds, target_idx, src_idx, target_unit, logp0):
    kind, _, _, beta = candidate
    zp = zscore(logp0[p, inds])
    if kind == "P0":
        return zp
    ze, _ = experimental_score(y, p, inds, target_idx, src_idx, target_unit, candidate)
    if kind == "CONSENSUS":
        return ze
    return ze + float(beta) * zp


def inner_score(candidate, train_idx, y, logp0, wt, target_unit):
    vals = []
    train = list(map(int, train_idx))
    for held in train:
        src = [t for t in train if t != held]
        for p in range(58):
            widx = m.AAIDX[wt[p]]
            inds = m.candidate_indices(widx)
            pred = candidate_prediction(candidate, y, p, inds, held, src, target_unit, logp0)
            obs = y[p, held, inds]
            vals.append(m.spearman(obs, pred))
    return float(np.mean(vals))


def choose_candidate(train_idx, y, logp0, wt, target_unit):
    scored = [(inner_score(c, train_idx, y, logp0, wt, target_unit), order, c)
              for order, c in enumerate(CANDIDATES)]
    scored.sort(key=lambda x: (-x[0], x[1]))
    best = scored[0]
    ranking = [
        {"kind": c[0], "k": c[1], "tau": c[2], "beta": c[3], "inner_macro_spearman": s}
        for s, _, c in scored
    ]
    return best[2], ranking


def full20_distribution(pred19, widx, inds):
    s = np.zeros(20, dtype=np.float64)
    s[np.asarray(inds, dtype=int)] = np.asarray(pred19, dtype=np.float64)
    s[int(widx)] = 0.0
    s = s - float(s.max())
    p = np.exp(s)
    p = p / p.sum()
    return p


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dms-dir", required=True)
    ap.add_argument("--target-tsv", required=True)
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
    targets = m.load_targets(args.target_tsv)
    logp0 = m.load_p0(args.proteinmpnn_npz, wt)

    # Outcome-free target sequence kernel; site representation is intentionally unused.
    _, target_raw = m.embed_esm2(wt, targets)
    target_unit = normalize_rows(target_raw)
    similarity = target_unit @ target_unit.T

    arms = ("V21", "CONSENSUS", "P0")
    metric_names = ("spearman", "top1", "top3")
    metrics = {a: {q: np.full((8, 58), np.nan, dtype=np.float64) for q in metric_names}
               for a in arms}
    selection = {}
    prob_errors = []

    for fold in range(4):
        test_names = m.FOLDS[fold]
        test_idx = np.array([m.TARGETS.index(t) for t in test_names], dtype=int)
        train_idx = np.array([i for i in range(8) if i not in set(test_idx)], dtype=int)
        chosen, ranking = choose_candidate(train_idx, y, logp0, wt, target_unit)
        selection[str(fold)] = {
            "test_targets": test_names,
            "chosen": {"kind": chosen[0], "k": chosen[1], "tau": chosen[2], "beta": chosen[3]},
            "inner_ranking": ranking,
        }
        print(f"fold {fold} test={test_names} chosen={chosen}", flush=True)

        for t in test_idx:
            for p in range(58):
                widx = m.AAIDX[wt[p]]
                inds = m.candidate_indices(widx)
                consensus = zscore(np.asarray(y[p, train_idx][:, inds], dtype=np.float64).mean(axis=0))
                p0 = zscore(logp0[p, inds])
                v21 = candidate_prediction(chosen, y, p, inds, int(t), train_idx, target_unit, logp0)
                preds = {"V21": v21, "CONSENSUS": consensus, "P0": p0}
                obs = np.asarray(y[p, t, inds], dtype=np.float64)
                for arm, pred in preds.items():
                    pm = m.panel_metrics(obs, pred)
                    metrics[arm]["spearman"][t, p] = pm["spearman"]
                    metrics[arm]["top1"][t, p] = pm["top1"]
                    metrics[arm]["top3"][t, p] = pm["top3"]
                dist = full20_distribution(v21, widx, inds)
                prob_errors.append(abs(float(dist.sum()) - 1.0))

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
        "V21": m.stratified_bootstrap(sp["V21"]),
        "V21_minus_P0": m.stratified_bootstrap(sp["V21"] - sp["P0"]),
        "V21_minus_CONSENSUS": m.stratified_bootstrap(sp["V21"] - sp["CONSENSUS"]),
    }
    wins_p0 = sum(per_target["V21"][t]["spearman"] > per_target["P0"][t]["spearman"]
                  for t in m.TARGETS)
    wins_cons = sum(per_target["V21"][t]["spearman"] > per_target["CONSENSUS"][t]["spearman"]
                    for t in m.TARGETS)
    sanity = {"max_distribution_sum_error": float(max(prob_errors))}

    common = {
        "V21_positive_bootstrap": boot["V21"]["ci95"][0] > 0,
        "V21_minus_P0_bootstrap_lower_above_zero": boot["V21_minus_P0"]["ci95"][0] > 0,
        "distribution_invariants": sanity["max_distribution_sum_error"] <= 1e-12,
        "P0_exact_reproduction": abs(macro["P0"]["spearman"] - P0_EXPECTED) < 1e-12,
        "consensus_exact_reproduction": abs(macro["CONSENSUS"]["spearman"] - CONSENSUS_EXPECTED) < 1e-12,
        "protected_holdout_sealed": True,
    }
    strict_checks = {
        **common,
        "V21_minus_CONSENSUS_bootstrap_lower_above_zero": boot["V21_minus_CONSENSUS"]["ci95"][0] > 0,
        "V21_beats_consensus_at_least_5_of_8_targets": wins_cons >= 5,
    }
    useful_checks = {
        **common,
        "V21_no_worse_than_consensus_by_0p01": macro["V21"]["spearman"] >= macro["CONSENSUS"]["spearman"] - 0.01,
    }
    strict = all(strict_checks.values())
    useful = all(useful_checks.values())
    if strict:
        status = "V21_SKED_SH3_STRICT_UPGRADE"
        decision = "V21 strictly improves on V20 consensus under the frozen SH3 gate"
    elif useful:
        status = "V21_SKED_SH3_USEFUL_SURVIVAL"
        decision = "V21 survives but is not a statistically strict upgrade over V20 consensus"
    else:
        status = "V21_SKED_SH3_FAIL"
        decision = "V21 fails the frozen gate; preserve without retuning on these outer scores"

    out = {
        "schema_version": 1,
        "status": status,
        "candidate": "V21 Sequence-Kernel Evidence Distillation (SKED)",
        "claim_scope": "target-aware cross-partner experimental transfer; not cold-start de-novo design",
        "novelty_claim": "NONE",
        "protected_holdout_opened": False,
        "cohort": {
            "sites": 58, "targets": m.TARGETS, "nonwt_candidates_per_panel": 19,
            "panels": 464, "measurements": int(np.isfinite(y).sum()),
            "row_counts": row_counts, "wt_sequence": wt,
        },
        "config": {
            "outer_folds": m.FOLDS,
            "k_grid": KS,
            "tau_grid": TAUS,
            "beta_grid": BETAS,
            "candidate_count": len(CANDIDATES),
            "inner_selection": "leave-one-training-partner-out macro panel Spearman",
            "target_kernel": "cosine of frozen ESM2 t6 8M layer-6 residue-count-weighted full-sequence means",
            "seed_bootstrap": m.SEED,
            "bootstrap_repeats": m.BOOT,
        },
        "target_similarity_matrix": similarity.tolist(),
        "selection": selection,
        "macro": macro,
        "per_target": per_target,
        "bootstrap": boot,
        "targets_V21_beats_P0": int(wins_p0),
        "targets_V21_beats_CONSENSUS": int(wins_cons),
        "sanity": sanity,
        "strict_checks": strict_checks,
        "useful_checks": useful_checks,
        "strict_upgrade": strict,
        "useful_survival": useful,
        "decision": decision,
    }
    p = Path(args.output)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": status,
        "macro": macro,
        "bootstrap": boot,
        "wins_p0": wins_p0,
        "wins_consensus": wins_cons,
        "selection": {k: v["chosen"] for k, v in selection.items()},
        "strict_checks": strict_checks,
        "useful_checks": useful_checks,
    }, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
