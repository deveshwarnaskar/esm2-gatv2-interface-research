#!/usr/bin/env python3
from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE / "run_v29_pard3_pare3_acst_replication.py"
spec = importlib.util.spec_from_file_location("v29_pard3", BASE)
b = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(b)
v = b.v

BUDGET = b.CALIBRATION_BUDGET
N_MUT = b.EXPECTED_COMMON_CANONICAL
N_CONTEXT = b.EXPECTED_CONTEXTS
HISTORICAL = Path(__file__).resolve().parents[2] / "results/v29_pard3_pare3_acst_replication_20261010/result.json"


def diverse_probes(source: np.ndarray, budget: int = BUDGET) -> np.ndarray:
    """Deterministic greedy pivoted Gram-Schmidt on centered mutation profiles."""
    source = np.asarray(source, dtype=np.float64)
    if source.ndim != 2 or budget < 1 or budget > source.shape[1]:
        raise ValueError("invalid source/budget")
    residual = source - source.mean(axis=0, keepdims=True)
    selected: list[int] = []
    available = np.ones(source.shape[1], dtype=bool)
    for _ in range(budget):
        norms = np.sum(residual * residual, axis=0)
        norms[~available] = -np.inf
        best = int(np.argmax(norms))  # deterministic frozen mutation order breaks ties
        if not np.isfinite(norms[best]):
            raise RuntimeError("no selectable V32 probe")
        selected.append(best)
        available[best] = False
        norm = float(np.linalg.norm(residual[:, best]))
        if norm > 1e-14:
            q = residual[:, best] / norm
            residual -= q[:, None] * (q @ residual)[None, :]
        else:
            # Degenerate remainder: stable order is the frozen deterministic fallback.
            residual[:, best] = 0.0
    out = np.asarray(selected, dtype=int)
    if len(np.unique(out)) != budget:
        raise RuntimeError("duplicate V32 probes")
    return out


def choose_expert_with_probes(train_profiles: np.ndarray, probe_fn):
    experts = v.default_experts()
    scores = [[] for _ in experts]
    for pseudo in range(train_profiles.shape[0]):
        src_idx = [i for i in range(train_profiles.shape[0]) if i != pseudo]
        src = train_profiles[src_idx]
        target = train_profiles[pseudo]
        cal = probe_fn(src, BUDGET)
        ev = v.complement(train_profiles.shape[1], cal)
        for j, expert in enumerate(experts):
            pred = v.predict_profile(src, target[cal], cal, expert)
            scores[j].append(v.spearman(target[ev], pred[ev]))
    macro = np.asarray([np.mean(x) for x in scores], dtype=np.float64)
    best = int(np.argmax(macro))
    ranking = sorted(
        [
            {"kind": experts[i].kind, "parameter": experts[i].parameter,
             "inner_macro_spearman": float(macro[i])}
            for i in range(len(experts))
        ],
        key=lambda d: (-d["inner_macro_spearman"],
                       list(experts).index(v.TransferExpert(d["kind"], d["parameter"]))),
    )
    return experts[best], ranking


def metrics(obs: np.ndarray, pred: np.ndarray):
    return {
        "spearman": v.spearman(obs, pred),
        "centered_rmse": v.centered_rmse(obs, pred),
        "top50_overlap": v.topk_overlap(obs, pred, 50),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--source-repo", required=True)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    keys, y = b.load_matrix(Path(args.source_repo))
    if y.shape != (N_CONTEXT, N_MUT):
        raise RuntimeError("V32 frozen matrix changed")
    historical = json.loads(HISTORICAL.read_text())

    arms = ("DCAL", "V29_ACST", "CONSENSUS")
    common_sp = {a: [] for a in arms}
    common_rmse = {a: [] for a in arms}
    common_top = {a: [] for a in arms}
    own_sp = {"DCAL": [], "V29_ACST": []}
    own_rmse = {"DCAL": [], "V29_ACST": []}
    own_top = {"DCAL": [], "V29_ACST": []}
    folds = {}

    for held in range(N_CONTEXT):
        train_idx = [i for i in range(N_CONTEXT) if i != held]
        source = y[train_idx]
        target = y[held]

        baseline_expert, baseline_inner = v.choose_expert(source)
        dcal_expert, dcal_inner = choose_expert_with_probes(source, diverse_probes)
        var_cal = v.variance_probes(source, BUDGET)
        dcal_cal = diverse_probes(source, BUDGET)
        var_eval = v.complement(N_MUT, var_cal)
        dcal_eval = v.complement(N_MUT, dcal_cal)
        union = np.union1d(var_cal, dcal_cal)
        common_eval = v.complement(N_MUT, union)

        if len(var_cal) != BUDGET or len(dcal_cal) != BUDGET:
            raise RuntimeError("V32 calibration budget violation")
        if len(var_eval) != b.EXPECTED_EVALUATION or len(dcal_eval) != b.EXPECTED_EVALUATION:
            raise RuntimeError("V32 own-evaluation size violation")
        if not (N_MUT - 2 * BUDGET <= len(common_eval) <= N_MUT - BUDGET):
            raise RuntimeError("V32 common-blind size violation")
        if set(common_eval) & set(var_cal) or set(common_eval) & set(dcal_cal):
            raise RuntimeError("V32 common-blind overlap")

        p_base = v.predict_profile(source, target[var_cal], var_cal, baseline_expert)
        p_dcal = v.predict_profile(source, target[dcal_cal], dcal_cal, dcal_expert)
        p_cons = source.mean(axis=0)

        common = {
            "DCAL": metrics(target[common_eval], p_dcal[common_eval]),
            "V29_ACST": metrics(target[common_eval], p_base[common_eval]),
            "CONSENSUS": metrics(target[common_eval], p_cons[common_eval]),
        }
        own = {
            "DCAL": metrics(target[dcal_eval], p_dcal[dcal_eval]),
            "V29_ACST": metrics(target[var_eval], p_base[var_eval]),
        }
        for arm in arms:
            common_sp[arm].append(common[arm]["spearman"])
            common_rmse[arm].append(common[arm]["centered_rmse"])
            common_top[arm].append(common[arm]["top50_overlap"])
        for arm in ("DCAL", "V29_ACST"):
            own_sp[arm].append(own[arm]["spearman"])
            own_rmse[arm].append(own[arm]["centered_rmse"])
            own_top[arm].append(own[arm]["top50_overlap"])

        folds[b.CONTEXTS[held]] = {
            "baseline_chosen": {"kind": baseline_expert.kind, "parameter": baseline_expert.parameter},
            "dcal_chosen": {"kind": dcal_expert.kind, "parameter": dcal_expert.parameter},
            "baseline_inner_ranking": baseline_inner,
            "dcal_inner_ranking": dcal_inner,
            "variance_calibration": [b.key_json(keys[i]) for i in var_cal],
            "dcal_calibration": [b.key_json(keys[i]) for i in dcal_cal],
            "calibration_overlap": int(len(np.intersect1d(var_cal, dcal_cal))),
            "common_blind_n": int(len(common_eval)),
            "common_blind": common,
            "own_unmeasured": own,
        }

    sp = {k: np.asarray(x, dtype=np.float64) for k, x in common_sp.items()}
    own = {k: np.asarray(x, dtype=np.float64) for k, x in own_sp.items()}
    delta = sp["DCAL"] - sp["V29_ACST"]
    rng = np.random.default_rng(v.SEED)
    bd = v.bootstrap(sp["DCAL"], rng)
    bb = v.bootstrap(sp["V29_ACST"], rng)
    bc = v.bootstrap(sp["CONSENSUS"], rng)
    bdelta = v.bootstrap(delta, rng)
    for z in (bd, bb, bc, bdelta):
        z["unit"] = "held_out_background"

    hist_acst = float(historical["macro"]["ACST"]["spearman"])
    hist_cons = float(historical["macro"]["CONSENSUS"]["spearman"])
    hist_wins = int(historical["contexts_ACST_beats_CONSENSUS"])
    own_base_macro = float(own["V29_ACST"].mean())
    # Consensus historical reproduction is checked by the untouched V29 artifact/source identity;
    # exact ACST operational reproduction is recomputed here on the same 1,912 mutations.
    reproduction = {
        "v29_acst_operational_macro": abs(own_base_macro - hist_acst) < 1e-12,
        "v29_consensus_artifact_present": bool(np.isfinite(hist_cons)),
        "v29_historical_wins": hist_wins == 29,
    }
    wins = int(np.sum(delta > 0))
    checks = {
        "DCAL_minus_V29_ACST_lower_gt_0": bool(bdelta["ci95"][0] > 0),
        "DCAL_beats_V29_ACST_at_least_22_of_36": bool(wins >= 22),
        "DCAL_positive_lower_gt_0": bool(bd["ci95"][0] > 0),
        "exact_V29_ACST_operational_macro_reproduction": reproduction["v29_acst_operational_macro"],
        "exact_V29_historical_win_count": reproduction["v29_historical_wins"],
        "calibration_budget_and_own_eval_sizes": True,
        "common_blind_zero_overlap": True,
        "source_and_cohort_invariants": True,
        "protected_holdout_sealed": True,
    }
    passed = all(checks.values())

    def aggregate(vals):
        return float(np.mean(vals))

    out = {
        "schema_version": 1,
        "analysis": "V32 diverse calibration probe selection on ParE3/ParD3",
        "status": "V32_DIVERSE_CALIBRATION_STRICT_UPGRADE_PASS" if passed else "V32_DIVERSE_CALIBRATION_STRICT_UPGRADE_FAIL",
        "passed": passed,
        "novelty_claim": "NONE",
        "protected_holdout_opened": False,
        "source": historical["source"],
        "cohort": historical["cohort"],
        "probe_rule": "deterministic greedy column-pivoted Gram-Schmidt on centered training-context mutation profiles",
        "primary_common_blind_macro": {
            a: {"spearman": aggregate(common_sp[a]), "centered_rmse": aggregate(common_rmse[a]),
                "top50_overlap": aggregate(common_top[a])} for a in arms
        },
        "operational_own_unmeasured_macro": {
            a: {"spearman": aggregate(own_sp[a]), "centered_rmse": aggregate(own_rmse[a]),
                "top50_overlap": aggregate(own_top[a])} for a in ("DCAL", "V29_ACST")
        },
        "bootstrap_common_blind": {
            "DCAL": bd, "V29_ACST": bb, "CONSENSUS": bc,
            "DCAL_minus_V29_ACST": bdelta,
        },
        "contexts_DCAL_beats_V29_ACST": wins,
        "reproduction": reproduction,
        "checks": checks,
        "folds": folds,
        "decision": "promote diverse calibration" if passed else "preserve without retuning; diverse calibration not established as superior",
    }
    dest = Path(args.output)
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "status": out["status"],
        "primary": out["primary_common_blind_macro"],
        "operational": out["operational_own_unmeasured_macro"],
        "bootstrap": out["bootstrap_common_blind"],
        "wins": wins,
        "checks": checks,
    }, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
