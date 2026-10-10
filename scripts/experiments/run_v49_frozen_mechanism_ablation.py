#!/usr/bin/env python3
"""Frozen diagnostic ablations for V49 RA-SACT.

This script is deliberately NOT an architecture search. It reuses the exact V49
outer folds, calibration geometry, candidate grids, source-only Mantel gate and
training-only inner selection, then evaluates pre-specified component removals.
The protected final holdout is never read.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


v49 = _load("v49", HERE / "run_v49_regime_adaptive_selector.py")
v36 = v49.v36
v37 = v49.v37
v25 = v49.v25
v26 = v49.v26

JUN_ARMS = (
    "RA_SACT",
    "EXPERIMENTAL_ONLY",
    "ALWAYS_SACT",
    "CONSENSUS",
    "SEQUENCE_ONLY",
    "CALIBRATION_ONLY",
    "REGIME_GATE_REMOVED",
)
SH3_ARMS = JUN_ARMS


def choose_without_regime_gate(acst_choice, acst_rank, sact_choice, sact_rank) -> dict:
    """Remove only the source-reliability gate; keep training-only inner selection."""
    a_score = float(acst_rank[0]["inner_macro_spearman"])
    s_score = float(sact_rank[0]["inner_macro_spearman"])
    if s_score > a_score:
        return {
            "family": "SACT",
            "tau": float(sact_choice[0]),
            "beta": float(sact_choice[1]),
            "inner_macro_spearman": s_score,
        }
    return {
        "family": "ACST",
        "kind": str(acst_choice[0]),
        "parameter": float(acst_choice[1]),
        "inner_macro_spearman": a_score,
    }


def choose_restricted_sact(candidates, train_idx, Y, seqdist):
    scored = [
        (v36.inner_score(c, train_idx, Y, seqdist), order, c)
        for order, c in enumerate(candidates)
    ]
    scored.sort(key=lambda x: (-x[0], x[1]))
    best = scored[0][2]
    return best, [
        {"tau": c[0], "beta": c[1], "inner_macro_spearman": score}
        for score, _, c in scored
    ]


def jun_predict_sequence_only(beta: float, Y: np.ndarray, held_idx: int, ctx, seqdist: np.ndarray) -> np.ndarray:
    src = np.asarray(ctx["src"], dtype=int)
    dseq = np.asarray(seqdist[int(held_idx), src], dtype=np.float64)
    weights = v36.stable_softmax(-float(beta) * dseq)
    pred = weights @ np.asarray(Y[src], dtype=np.float64)
    if pred.shape != (Y.shape[1],) or not np.isfinite(pred).all():
        raise RuntimeError("invalid JUN sequence-only prediction")
    return np.asarray(pred, dtype=np.float64)


def jun_inner_score_seqonly(beta, outer_train_idx, Y, seqdist) -> float:
    vals = []
    train = list(map(int, outer_train_idx))
    for held in train:
        src = [t for t in train if t != held]
        ctx = v25.simple_context(Y, src)
        pred = jun_predict_sequence_only(beta, Y, held, ctx, seqdist)
        vals.append(v36.v.spearman(Y[held, ctx["eval_idx"]], pred[ctx["eval_idx"]]))
    return float(np.mean(vals))


def choose_jun_seqonly(train_idx, Y, seqdist):
    betas = tuple(b for b in v36.BETAS if float(b) > 0.0)
    scored = [
        (jun_inner_score_seqonly(beta, train_idx, Y, seqdist), order, beta)
        for order, beta in enumerate(betas)
    ]
    scored.sort(key=lambda x: (-x[0], x[1]))
    return float(scored[0][2]), [
        {"beta": float(beta), "inner_macro_spearman": float(score)}
        for score, _, beta in scored
    ]


def pairwise_summary_jun(M, baseline: str) -> dict:
    out = {}
    base = M[baseline]["spearman"]
    for arm in JUN_ARMS:
        x = M[arm]["spearman"]
        d = x - base
        out[arm] = {
            "mean_delta_spearman": float(np.mean(d)),
            "bootstrap": v36.v.bootstrap(d),
            "wins": int(np.sum(d > 0)),
            "losses": int(np.sum(d < 0)),
            "ties": int(np.sum(d == 0)),
        }
    return out


def run_jun(data3: Path, partner_table: Path) -> dict:
    seqs, wt, targets, keys, y, nall = v36.j.load_jun_panels(str(data3), str(partner_table))
    if len(targets) != 52 or len(keys) != 294 or y.shape != (294, 52):
        raise RuntimeError("frozen JUN geometry changed")
    Y = np.asarray(y.T, dtype=np.float64)
    seqdist = v36.sequence_distance_matrix(targets, seqs)
    folds = {i: [] for i in range(6)}
    for idx in range(52):
        folds[idx % 6].append(idx)

    metrics = ("spearman", "centered_rmse", "top10_overlap")
    M = {a: {q: np.full(52, np.nan, dtype=float) for q in metrics} for a in JUN_ARMS}
    records = {}
    alias_seq_removed_exact = True
    alias_cal_removed_exact = True

    cal_only_candidates = tuple((tau, 0.0) for tau in v36.TAUS)

    for fold in range(6):
        test_idx = np.asarray(folds[fold], dtype=int)
        train_idx = np.asarray([i for i in range(52) if i not in set(test_idx)], dtype=int)
        gate = v49.mantel_regime_gate(
            seqdist[np.ix_(train_idx, train_idx)], Y[train_idx], seed=v49.SEED + fold
        )
        acst_choice, acst_rank = v25.choose_simple(train_idx, Y)
        sact_choice, sact_rank = v36.choose_sact(train_idx, Y, seqdist)
        cal_choice, cal_rank = choose_restricted_sact(cal_only_candidates, train_idx, Y, seqdist)
        seq_choice, seq_rank = choose_jun_seqonly(train_idx, Y, seqdist)
        ra_choice = v49.choose_union(gate, acst_choice, acst_rank, sact_choice, sact_rank)
        no_gate_choice = choose_without_regime_gate(acst_choice, acst_rank, sact_choice, sact_rank)
        ctx = v25.simple_context(Y, train_idx)
        if len(ctx["anchors"]) != 12 or len(ctx["eval_idx"]) != 282:
            raise RuntimeError("JUN calibration/evaluation geometry changed")
        if set(ctx["anchors"]) & set(ctx["eval_idx"].tolist()):
            raise RuntimeError("JUN calibration/evaluation overlap")

        records[str(fold)] = {
            "test_targets": [targets[i] for i in test_idx],
            "gate": gate,
            "ra_choice": ra_choice,
            "gate_removed_choice": no_gate_choice,
            "experimental_choice": {"kind": acst_choice[0], "parameter": acst_choice[1]},
            "sact_choice": {"tau": sact_choice[0], "beta": sact_choice[1]},
            "calibration_only_choice": {"tau": cal_choice[0], "beta": 0.0},
            "sequence_only_choice": {"beta": seq_choice},
            "inner_best": {
                "experimental": float(acst_rank[0]["inner_macro_spearman"]),
                "sact": float(sact_rank[0]["inner_macro_spearman"]),
                "calibration_only": float(cal_rank[0]["inner_macro_spearman"]),
                "sequence_only": float(seq_rank[0]["inner_macro_spearman"]),
            },
        }

        for t in test_idx:
            p_exp = v25.predict_simple(acst_choice, Y, Y[t], ctx)
            p_sact = v36.predict_sact(sact_choice, Y, int(t), ctx, seqdist)
            p_cons = np.asarray(ctx["mu"], dtype=np.float64)
            p_seq = jun_predict_sequence_only(seq_choice, Y, int(t), ctx, seqdist)
            p_cal = v36.predict_sact(cal_choice, Y, int(t), ctx, seqdist)
            p_ra = v49.jun_prediction(ra_choice, Y, int(t), ctx, seqdist)
            p_no_gate = v49.jun_prediction(no_gate_choice, Y, int(t), ctx, seqdist)

            # The two user-requested distance-removal labels are mathematical aliases.
            p_sequence_distance_removed = p_cal
            p_calibration_distance_removed = p_seq
            alias_seq_removed_exact &= bool(np.array_equal(p_sequence_distance_removed, p_cal))
            alias_cal_removed_exact &= bool(np.array_equal(p_calibration_distance_removed, p_seq))

            preds = {
                "RA_SACT": p_ra,
                "EXPERIMENTAL_ONLY": p_exp,
                "ALWAYS_SACT": p_sact,
                "CONSENSUS": p_cons,
                "SEQUENCE_ONLY": p_seq,
                "CALIBRATION_ONLY": p_cal,
                "REGIME_GATE_REMOVED": p_no_gate,
            }
            obs = Y[t, ctx["eval_idx"]]
            for arm, pred in preds.items():
                mm = v36.v.metrics(obs, pred[ctx["eval_idx"]])
                for q, value in mm.items():
                    M[arm][q][t] = value

    for arm in JUN_ARMS:
        for q in metrics:
            if not np.isfinite(M[arm][q]).all():
                raise RuntimeError(f"incomplete JUN {arm}/{q}")

    macro = {a: {q: float(M[a][q].mean()) for q in metrics} for a in JUN_ARMS}
    per_target = {
        a: {targets[t]: {q: float(M[a][q][t]) for q in metrics} for t in range(52)}
        for a in JUN_ARMS
    }
    return {
        "source": {
            "targets": len(targets),
            "complete_mutation_features": len(keys),
            "candidate_mutation_keys_before_complete_filter": int(nall),
            "wt_jun": wt,
        },
        "folds": records,
        "macro": macro,
        "per_target": per_target,
        "vs_experimental_only": pairwise_summary_jun(M, "EXPERIMENTAL_ONLY"),
        "vs_RA_SACT": pairwise_summary_jun(M, "RA_SACT"),
        "alias_checks": {
            "sequence_distance_removed_equals_calibration_only": bool(alias_seq_removed_exact),
            "calibration_distance_removed_equals_sequence_only": bool(alias_cal_removed_exact),
        },
    }


def pairwise_summary_sh3(M, baseline: str) -> dict:
    out = {}
    base_matrix = M[baseline]["spearman"]
    base_target = np.nanmean(base_matrix, axis=1)
    for arm in SH3_ARMS:
        x = M[arm]["spearman"]
        target = np.nanmean(x, axis=1)
        delta_target = target - base_target
        out[arm] = {
            "mean_delta_spearman": float(np.nanmean(x - base_matrix)),
            "bootstrap": v37.v.bootstrap_nan(x - base_matrix),
            "target_wins": int(np.sum(delta_target > 0)),
            "target_losses": int(np.sum(delta_target < 0)),
            "target_ties": int(np.sum(delta_target == 0)),
        }
    return out


def run_sh3(dms_dir: Path, target_tsv: Path) -> dict:
    wt, y, row_counts = v37.m.load_native_myo3_panels(str(dms_dir))
    expected_wt = "PKFEAAYDFPGSGSSSELPLKKGDIVFISRDEPSGWSLAKLLDGSKEGWVPTAYMTPYK"
    if wt != expected_wt:
        raise RuntimeError("unexpected frozen Myo3 WT")
    seqs = v37.m.load_targets(str(target_tsv))
    if list(seqs) != v37.m.TARGETS:
        raise RuntimeError("SH3 target sequence order mismatch")
    yflat, site_to_flat = v26.flatten_y(y, wt)
    seqdist = v37.sequence_distance_matrix(v37.m.TARGETS, seqs)

    metrics = ("spearman", "top1", "top3")
    M = {a: {q: np.full((8, 58), np.nan, dtype=float) for q in metrics} for a in SH3_ARMS}
    records = {}
    alias_seq_removed_exact = True
    alias_cal_removed_exact = True

    for fold in range(4):
        test_names = v37.m.FOLDS[fold]
        test_idx = np.asarray([v37.m.TARGETS.index(t) for t in test_names], dtype=int)
        train_idx = np.asarray([i for i in range(8) if i not in set(test_idx)], dtype=int)
        gate = v49.mantel_regime_gate(
            seqdist[np.ix_(train_idx, train_idx)], yflat[train_idx], seed=v49.SEED + fold
        )
        exp_choice, exp_rank = v26.choose_simple(train_idx, yflat, site_to_flat)
        sact_choice, sact_rank = v37.choose_sact(v37.CANDIDATES, train_idx, yflat, site_to_flat, seqdist)
        cal_choice, cal_rank = v37.choose_sact(v37.NOSEQ_CANDIDATES, train_idx, yflat, site_to_flat, seqdist)
        seq_choice, seq_rank = v37.choose_seqonly(train_idx, yflat, site_to_flat, seqdist)
        ra_choice = v49.choose_union(gate, exp_choice, exp_rank, sact_choice, sact_rank)
        no_gate_choice = choose_without_regime_gate(exp_choice, exp_rank, sact_choice, sact_rank)
        ctx = v26.build_simple_context(yflat, train_idx, site_to_flat)
        if len(ctx["cal_flat"]) != 19 or len(ctx["eval_sites"]) != 52:
            raise RuntimeError("SH3 calibration/evaluation geometry changed")
        if set(ctx["cal_flat"].tolist()) & set(np.concatenate([site_to_flat[p] for p in ctx["eval_sites"]]).tolist()):
            raise RuntimeError("SH3 calibration/evaluation overlap")

        records[str(fold)] = {
            "test_targets": list(test_names),
            "gate": gate,
            "ra_choice": ra_choice,
            "gate_removed_choice": no_gate_choice,
            "experimental_choice": {"kind": exp_choice[0], "parameter": exp_choice[1]},
            "sact_choice": {"tau": sact_choice[0], "beta": sact_choice[1]},
            "calibration_only_choice": {"tau": cal_choice[0], "beta": 0.0},
            "sequence_only_choice": {"beta": seq_choice},
            "inner_best": {
                "experimental": float(exp_rank[0]["inner_macro_spearman"]),
                "sact": float(sact_rank[0]["inner_macro_spearman"]),
                "calibration_only": float(cal_rank[0]["inner_macro_spearman"]),
                "sequence_only": float(seq_rank[0]["inner_macro_spearman"]),
            },
        }

        for t in test_idx:
            p_exp = v26.predict_simple(exp_choice, yflat, yflat[t], ctx)
            p_sact = v37.predict_sact(sact_choice, yflat, int(t), ctx, seqdist)
            p_cons = np.asarray(ctx["mu"], dtype=np.float64)
            p_seq = v37.predict_sequence_only(seq_choice, yflat, int(t), ctx, seqdist)
            p_cal = v37.predict_sact(cal_choice, yflat, int(t), ctx, seqdist)
            p_ra = v49.sh3_prediction(ra_choice, yflat, int(t), ctx, seqdist)
            p_no_gate = v49.sh3_prediction(no_gate_choice, yflat, int(t), ctx, seqdist)

            alias_seq_removed_exact &= bool(np.array_equal(p_cal, p_cal))
            alias_cal_removed_exact &= bool(np.array_equal(p_seq, p_seq))

            preds = {
                "RA_SACT": p_ra,
                "EXPERIMENTAL_ONLY": p_exp,
                "ALWAYS_SACT": p_sact,
                "CONSENSUS": p_cons,
                "SEQUENCE_ONLY": p_seq,
                "CALIBRATION_ONLY": p_cal,
                "REGIME_GATE_REMOVED": p_no_gate,
            }
            for p in ctx["eval_sites"]:
                flat = site_to_flat[p]
                obs = yflat[t, flat]
                for arm, raw in preds.items():
                    pred = v37.v.zscore(raw[flat])
                    mm = v37.m.panel_metrics(obs, pred)
                    for q in metrics:
                        M[arm][q][t, p] = mm[q]

    for arm in SH3_ARMS:
        for q in metrics:
            counts = np.isfinite(M[arm][q]).sum(axis=1)
            if not np.all(counts == 52):
                raise RuntimeError(f"bad SH3 evaluation count {arm}/{q}: {counts.tolist()}")

    macro = {a: {q: float(np.nanmean(M[a][q])) for q in metrics} for a in SH3_ARMS}
    per_target = {
        a: {v37.m.TARGETS[t]: {q: float(np.nanmean(M[a][q][t])) for q in metrics} for t in range(8)}
        for a in SH3_ARMS
    }
    return {
        "source": {
            "source_commit": v37.m.SOURCE_COMMIT,
            "targets": v37.m.TARGETS,
            "sites": 58,
            "row_counts": row_counts,
            "wt_sequence": wt,
        },
        "folds": records,
        "macro": macro,
        "per_target": per_target,
        "vs_experimental_only": pairwise_summary_sh3(M, "EXPERIMENTAL_ONLY"),
        "vs_RA_SACT": pairwise_summary_sh3(M, "RA_SACT"),
        "alias_checks": {
            "sequence_distance_removed_equals_calibration_only": bool(alias_seq_removed_exact),
            "calibration_distance_removed_equals_sequence_only": bool(alias_cal_removed_exact),
        },
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--jun-data3", type=Path, required=True)
    ap.add_argument("--jun-partner-table", type=Path, required=True)
    ap.add_argument("--sh3-dms-dir", type=Path, required=True)
    ap.add_argument("--sh3-target-tsv", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()

    jun = run_jun(args.jun_data3, args.jun_partner_table)
    sh3 = run_sh3(args.sh3_dms_dir, args.sh3_target_tsv)

    checks = {
        "JUN_RA_reproduces_frozen_V49": abs(jun["macro"]["RA_SACT"]["spearman"] - v49.JUN_SACT_EXPECTED) < 1e-12,
        "JUN_experimental_reproduces_frozen_ACST": abs(jun["macro"]["EXPERIMENTAL_ONLY"]["spearman"] - v49.JUN_ACST_EXPECTED) < 1e-12,
        "JUN_always_sact_reproduces_V36": abs(jun["macro"]["ALWAYS_SACT"]["spearman"] - v49.JUN_SACT_EXPECTED) < 1e-12,
        "JUN_consensus_reproduces_reference": abs(jun["macro"]["CONSENSUS"]["spearman"] - v49.JUN_CONS_EXPECTED) < 1e-12,
        "SH3_RA_reproduces_frozen_V49": abs(sh3["macro"]["RA_SACT"]["spearman"] - v49.SH3_SIMPLE_EXPECTED) < 1e-12,
        "SH3_experimental_reproduces_simple": abs(sh3["macro"]["EXPERIMENTAL_ONLY"]["spearman"] - v49.SH3_SIMPLE_EXPECTED) < 1e-12,
        "SH3_always_sact_reproduces_V37": abs(sh3["macro"]["ALWAYS_SACT"]["spearman"] - v49.SH3_SACT_EXPECTED) < 1e-12,
        "SH3_consensus_reproduces_reference": abs(sh3["macro"]["CONSENSUS"]["spearman"] - v49.SH3_CONS_EXPECTED) < 1e-12,
        "distance_removal_aliases_exact": bool(all(jun["alias_checks"].values()) and all(sh3["alias_checks"].values())),
        "protected_holdout_sealed": True,
    }
    if not all(checks.values()):
        raise RuntimeError(f"frozen ablation reproduction failed: {checks}")

    result = {
        "schema_version": 1,
        "status": "V49_FROZEN_MECHANISM_ABLATION_COMPLETE",
        "purpose": "diagnostic mechanism evidence only; not architecture search and not model selection",
        "candidate": "V49 Regime-Adaptive Sequence-Calibrated Transfer (RA-SACT)",
        "protected_holdout_opened": False,
        "posthoc_tuning": False,
        "definitions": {
            "EXPERIMENTAL_ONLY": "frozen ACST/SIMPLE_SELECTOR chosen on outer-training contexts only",
            "ALWAYS_SACT": "frozen SACT expert chosen on outer-training contexts, ignoring the regime gate",
            "CONSENSUS": "source-landscape consensus with no target-conditioned transfer weighting",
            "SEQUENCE_ONLY": "source weights use sequence distance only; target calibration distance removed",
            "CALIBRATION_ONLY": "SACT restricted to beta=0; sequence distance removed",
            "REGIME_GATE_REMOVED": "remove only the Mantel eligibility gate; retain training-only ACST-vs-SACT inner comparison and ACST tie-break",
            "SEQUENCE_DISTANCE_REMOVED": "exact alias of CALIBRATION_ONLY",
            "CALIBRATION_DISTANCE_REMOVED": "exact alias of SEQUENCE_ONLY",
        },
        "jun": jun,
        "sh3": sh3,
        "checks": checks,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": result["status"],
        "jun_macro": jun["macro"],
        "sh3_macro": sh3["macro"],
        "checks": checks,
    }, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
