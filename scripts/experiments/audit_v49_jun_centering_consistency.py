#!/usr/bin/env python3
"""Post-hoc V49 protocol-fidelity audit for the JUN SACT calibration distance.

This script does NOT retune or redefine V49. It compares:
1. the frozen historical executable path, which inherits V36's uncentered
   anchor MSE inside SACT; and
2. the literal V49 preregistration wording, which says JUN SACT uses the
   exact V25 centered calibration MSE.

All folds, anchors, candidate grids, gate constants, tie breaking, metrics,
and source inputs stay frozen. The protected project holdout is never read.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
V49_PATH = HERE / "run_v49_regime_adaptive_selector.py"

spec = importlib.util.spec_from_file_location("v49", V49_PATH)
v49 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v49)

v36 = v49.v36
v25 = v49.v25


def centered_predict_sact(candidate, Y: np.ndarray, held_idx: int, ctx, seqdist: np.ndarray) -> np.ndarray:
    """Literal preregistered JUN SACT: V25 centered d_cal + V36 sequence term."""
    tau, beta = map(float, candidate)
    if tau <= 0 or beta < 0:
        raise ValueError("invalid SACT candidate")
    src = np.asarray(ctx["src"], dtype=int)
    dcal = v25.calibration_mse(Y, Y[int(held_idx)], ctx)
    dseq = np.asarray(seqdist[int(held_idx), src], dtype=np.float64)
    weights = v36.stable_softmax(-dcal / tau - beta * dseq)
    pred = weights @ np.asarray(Y[src], dtype=np.float64)
    if pred.shape != (Y.shape[1],) or not np.isfinite(pred).all():
        raise RuntimeError("invalid centered SACT prediction")
    return np.asarray(pred, dtype=np.float64)


def centered_inner_score(candidate, outer_train_idx, Y: np.ndarray, seqdist: np.ndarray) -> float:
    vals = []
    train = list(map(int, outer_train_idx))
    for held in train:
        src = [t for t in train if t != held]
        ctx = v25.simple_context(Y, src)
        pred = centered_predict_sact(candidate, Y, held, ctx, seqdist)
        vals.append(v36.v.spearman(Y[held, ctx["eval_idx"]], pred[ctx["eval_idx"]]))
    return float(np.mean(vals))


def choose_centered_sact(train_idx, Y: np.ndarray, seqdist: np.ndarray):
    scored = [
        (centered_inner_score(c, train_idx, Y, seqdist), order, c)
        for order, c in enumerate(v36.CANDIDATES)
    ]
    scored.sort(key=lambda x: (-x[0], x[1]))
    return scored[0][2], [
        {"tau": c[0], "beta": c[1], "inner_macro_spearman": score}
        for score, _, c in scored
    ]


def run_literal_prereg(data3: Path, partner_table: Path) -> dict:
    seqs, wt, targets, keys, y, nall = v36.j.load_jun_panels(str(data3), str(partner_table))
    if len(targets) != 52 or len(keys) != 294 or y.shape != (294, 52):
        raise RuntimeError("frozen JUN geometry changed")
    Y = np.asarray(y.T, dtype=np.float64)
    seqdist = v36.sequence_distance_matrix(targets, seqs)

    folds = {i: [] for i in range(6)}
    for idx in range(52):
        folds[idx % 6].append(idx)

    ra = np.full(52, np.nan, dtype=np.float64)
    ac = np.full(52, np.nan, dtype=np.float64)
    hist = np.full(52, np.nan, dtype=np.float64)
    prediction_equal_to_historical = np.zeros(52, dtype=bool)
    fold_records = {}

    for fold in range(6):
        test_idx = np.asarray(folds[fold], dtype=int)
        train_idx = np.asarray([i for i in range(52) if i not in set(test_idx)], dtype=int)
        gate = v49.mantel_regime_gate(
            seqdist[np.ix_(train_idx, train_idx)],
            Y[train_idx],
            seed=v49.SEED + fold,
        )
        acst_choice, acst_rank = v25.choose_simple(train_idx, Y)
        centered_choice, centered_rank = choose_centered_sact(train_idx, Y, seqdist)
        historical_choice, historical_rank = v36.choose_sact(train_idx, Y, seqdist)
        chosen = v49.choose_union(gate, acst_choice, acst_rank, centered_choice, centered_rank)
        ctx = v25.simple_context(Y, train_idx)

        fold_records[str(fold)] = {
            "gate": gate,
            "acst_choice": {"kind": acst_choice[0], "parameter": float(acst_choice[1])},
            "centered_sact_choice": {"tau": float(centered_choice[0]), "beta": float(centered_choice[1])},
            "historical_uncentered_sact_choice": {"tau": float(historical_choice[0]), "beta": float(historical_choice[1])},
            "acst_inner_best": float(acst_rank[0]["inner_macro_spearman"]),
            "centered_sact_inner_best": float(centered_rank[0]["inner_macro_spearman"]),
            "historical_uncentered_sact_inner_best": float(historical_rank[0]["inner_macro_spearman"]),
            "literal_prereg_chosen": chosen,
        }

        for t in test_idx:
            p_ac = v25.predict_simple(acst_choice, Y, Y[t], ctx)
            p_centered = centered_predict_sact(centered_choice, Y, int(t), ctx, seqdist)
            p_hist = v36.predict_sact(historical_choice, Y, int(t), ctx, seqdist)
            p_ra = p_centered if chosen["family"] == "SACT" else p_ac
            obs = Y[t, ctx["eval_idx"]]
            ra[t] = v36.v.spearman(obs, p_ra[ctx["eval_idx"]])
            ac[t] = v36.v.spearman(obs, p_ac[ctx["eval_idx"]])
            hist[t] = v36.v.spearman(obs, p_hist[ctx["eval_idx"]])
            prediction_equal_to_historical[t] = bool(np.array_equal(p_ra, p_hist))

    if not np.isfinite(ra).all() or not np.isfinite(ac).all() or not np.isfinite(hist).all():
        raise RuntimeError("incomplete JUN fidelity audit")

    delta = ra - ac
    literal_boot = v36.v.bootstrap(delta)
    eligible = sum(bool(fold_records[str(f)]["gate"]["eligible"]) for f in range(6))
    selected = sum(
        fold_records[str(f)]["literal_prereg_chosen"]["family"] == "SACT"
        and float(fold_records[str(f)]["literal_prereg_chosen"].get("beta", 0.0)) > 0
        for f in range(6)
    )
    wins = int(np.sum(ra > ac))

    literal_pass_checks = {
        "gate_eligible_at_least_4_of_6": bool(eligible >= 4),
        "sequence_expert_selected_at_least_4_of_6": bool(selected >= 4),
        "ra_minus_acst_bootstrap_lower_above_zero": bool(literal_boot["ci95"][0] > 0),
        "ra_beats_acst_at_least_31_of_52": bool(wins >= 31),
    }

    return {
        "source": {
            "targets": len(targets),
            "complete_mutation_features": len(keys),
            "candidate_mutation_keys_before_complete_filter": int(nall),
            "wt_jun": wt,
        },
        "folds": fold_records,
        "literal_prereg_centered": {
            "macro_spearman": float(ra.mean()),
            "acst_macro_spearman": float(ac.mean()),
            "mean_delta_vs_acst": float(delta.mean()),
            "delta_bootstrap": literal_boot,
            "wins_over_acst": wins,
            "gate_eligible_folds": int(eligible),
            "sequence_selected_folds": int(selected),
            "r1_jun_checks": literal_pass_checks,
            "r1_jun_checks_all_pass": bool(all(literal_pass_checks.values())),
        },
        "historical_uncentered_sact_recomputed": {
            "macro_spearman": float(hist.mean()),
            "expected_v36_macro_spearman": float(v49.JUN_SACT_EXPECTED),
            "matches_expected_1e_12": bool(abs(float(hist.mean()) - v49.JUN_SACT_EXPECTED) < 1e-12),
        },
        "literal_vs_historical": {
            "macro_spearman_difference": float(ra.mean() - hist.mean()),
            "targets_with_byte_equal_prediction": int(prediction_equal_to_historical.sum()),
            "targets": 52,
        },
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--jun-data3", type=Path, required=True)
    ap.add_argument("--jun-partner-table", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()

    out = {
        "schema_version": 1,
        "status": "V49_JUN_CENTERING_SPECIFICATION_AUDIT_COMPLETE",
        "audit_kind": "post-hoc protocol-fidelity audit; not architecture search",
        "frozen_historical_result_changed": False,
        "architecture_changed": False,
        "posthoc_tuning": False,
        "protected_holdout_opened": False,
        "freeze_commit": "341b9186d125e9fcb687cc2635dd97c13ff77fe4",
        "implementation_commit": "836a42e6e5bb850691c446b7a0d7def69a846743",
        "finding_under_test": (
            "freeze text says JUN SACT uses exact V25 centered calibration MSE; "
            "frozen implementation inherits V36 uncentered anchor MSE"
        ),
        "jun": run_literal_prereg(args.jun_data3, args.jun_partner_table),
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(out, indent=2, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
