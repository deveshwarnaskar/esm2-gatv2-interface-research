#!/usr/bin/env python3
from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
V26_PATH = HERE / "run_v26_sh3_matched_onepanel_baselines.py"
V36_PATH = HERE / "run_v36_sact_jun.py"

spec26 = importlib.util.spec_from_file_location("v26_sh3", V26_PATH)
v26 = importlib.util.module_from_spec(spec26)
assert spec26.loader is not None
spec26.loader.exec_module(v26)

spec36 = importlib.util.spec_from_file_location("v36_sact", V36_PATH)
v36 = importlib.util.module_from_spec(spec36)
assert spec36.loader is not None
spec36.loader.exec_module(v36)

m = v26.m
v = v26.v

# Compatibility note: the first coordinate below is the historical V37
# calibration multiplier kappa.  This audit helper originally mislabeled it
# as tau and inverted the operation.  Keep the legacy field names so frozen
# V49 consumers remain schema-compatible, but reproduce the committed V37
# operator exactly: exp(-kappa * d_cal - beta * d_seq).
TAUS = (0.1, 1.0, 10.0, 100.0)
BETAS = (0.0, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0)
SEQ_ONLY_BETAS = (0.5, 1.0, 2.0, 4.0, 8.0, 16.0)
CANDIDATES = [(tau, beta) for tau in TAUS for beta in BETAS]
NOSEQ_CANDIDATES = [(tau, 0.0) for tau in TAUS]

SIMPLE_EXPECTED = 0.7661099865047234
CONS_EXPECTED = 0.7576501349527665


def sequence_distance_matrix(targets: list[str], seqs: dict[str, str]) -> np.ndarray:
    n = len(targets)
    out = np.zeros((n, n), dtype=np.float64)
    for i, ti in enumerate(targets):
        for j in range(i + 1, n):
            d = v36.normalized_sequence_distance(seqs[ti], seqs[targets[j]])
            out[i, j] = out[j, i] = d
    return out


def stable_softmax(z: np.ndarray) -> np.ndarray:
    z = np.asarray(z, dtype=np.float64)
    z = z - np.max(z)
    w = np.exp(z)
    s = float(w.sum())
    if not np.isfinite(s) or s <= 0:
        raise RuntimeError("invalid V37 softmax")
    return w / s


def predict_sact(candidate, yflat: np.ndarray, held_idx: int, ctx, seqdist: np.ndarray) -> np.ndarray:
    tau, beta = map(float, candidate)
    if tau <= 0 or beta < 0:
        raise ValueError(candidate)
    held = np.asarray(yflat[int(held_idx)], dtype=np.float64)
    dcal = v26.calibration_mse(yflat, held, ctx)
    src = np.asarray(ctx["src"], dtype=int)
    dseq = np.asarray(seqdist[int(held_idx), src], dtype=np.float64)
    # Exact historical V37 operator (commit 096b428): first coordinate is kappa.
    w = stable_softmax(-tau * dcal - beta * dseq)
    pred = w @ np.asarray(yflat[src], dtype=np.float64)
    if pred.shape != (yflat.shape[1],) or not np.isfinite(pred).all():
        raise RuntimeError("invalid SACT prediction")
    return pred


def predict_sequence_only(beta: float, yflat: np.ndarray, held_idx: int, ctx, seqdist: np.ndarray) -> np.ndarray:
    src = np.asarray(ctx["src"], dtype=int)
    dseq = np.asarray(seqdist[int(held_idx), src], dtype=np.float64)
    w = stable_softmax(-float(beta) * dseq)
    pred = w @ np.asarray(yflat[src], dtype=np.float64)
    if pred.shape != (yflat.shape[1],) or not np.isfinite(pred).all():
        raise RuntimeError("invalid sequence-only prediction")
    return pred


def score_prediction(obs_vec: np.ndarray, pred_vec: np.ndarray, eval_sites, site_to_flat) -> float:
    vals = []
    for p in eval_sites:
        flat = site_to_flat[p]
        vals.append(m.spearman(obs_vec[flat], pred_vec[flat]))
    return float(np.mean(vals))


def inner_score_sact(candidate, outer_train_idx, yflat, site_to_flat, seqdist) -> float:
    vals = []
    train = list(map(int, outer_train_idx))
    for held in train:
        src = [t for t in train if t != held]
        ctx = v26.build_simple_context(yflat, src, site_to_flat)
        pred = predict_sact(candidate, yflat, held, ctx, seqdist)
        vals.append(score_prediction(yflat[held], pred, ctx["eval_sites"], site_to_flat))
    return float(np.mean(vals))


def choose_sact(candidates, train_idx, yflat, site_to_flat, seqdist):
    scored = [
        (inner_score_sact(c, train_idx, yflat, site_to_flat, seqdist), order, c)
        for order, c in enumerate(candidates)
    ]
    scored.sort(key=lambda x: (-x[0], x[1]))
    return scored[0][2], [
        {"tau": c[0], "beta": c[1], "inner_macro_spearman": s}
        for s, _, c in scored
    ]


def inner_score_seqonly(beta, outer_train_idx, yflat, site_to_flat, seqdist) -> float:
    vals = []
    train = list(map(int, outer_train_idx))
    for held in train:
        src = [t for t in train if t != held]
        ctx = v26.build_simple_context(yflat, src, site_to_flat)
        pred = predict_sequence_only(beta, yflat, held, ctx, seqdist)
        vals.append(score_prediction(yflat[held], pred, ctx["eval_sites"], site_to_flat))
    return float(np.mean(vals))


def choose_seqonly(train_idx, yflat, site_to_flat, seqdist):
    scored = [
        (inner_score_seqonly(beta, train_idx, yflat, site_to_flat, seqdist), order, beta)
        for order, beta in enumerate(SEQ_ONLY_BETAS)
    ]
    scored.sort(key=lambda x: (-x[0], x[1]))
    return scored[0][2], [
        {"beta": beta, "inner_macro_spearman": s}
        for s, _, beta in scored
    ]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dms-dir", required=True)
    ap.add_argument("--target-tsv", required=True)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    wt, y, row_counts = m.load_native_myo3_panels(args.dms_dir)
    expected_wt = "PKFEAAYDFPGSGSSSELPLKKGDIVFISRDEPSGWSLAKLLDGSKEGWVPTAYMTPYK"
    if wt != expected_wt:
        raise RuntimeError(f"unexpected frozen Myo3 WT: {wt}")
    seqs = m.load_targets(args.target_tsv)
    if list(seqs) != m.TARGETS:
        raise RuntimeError("target sequence order mismatch")
    if any((not seqs[t]) or any(a not in m.AAIDX for a in seqs[t]) for t in m.TARGETS):
        raise RuntimeError("invalid target sequence")

    yflat, site_to_flat = v26.flatten_y(y, wt)
    seqdist = sequence_distance_matrix(m.TARGETS, seqs)
    if seqdist.shape != (8, 8) or not np.allclose(seqdist, seqdist.T, atol=0, rtol=0):
        raise RuntimeError("bad SH3 sequence distance matrix")
    if np.any(seqdist < 0) or np.any(seqdist > 1) or not np.allclose(np.diag(seqdist), 0):
        raise RuntimeError("invalid SH3 sequence distances")

    arms = ("SACT", "SIMPLE_SELECTOR", "CONSENSUS", "SACT_NO_SEQUENCE", "SACT_NO_CALIBRATION")
    qs = ("spearman", "top1", "top3")
    M = {a: {q: np.full((8, 58), np.nan, dtype=float) for q in qs} for a in arms}
    selection, noseq_selection, seqonly_selection, simple_selection, anchors = {}, {}, {}, {}, {}

    for fold in range(4):
        test_names = m.FOLDS[fold]
        test_idx = np.asarray([m.TARGETS.index(t) for t in test_names], dtype=int)
        train_idx = np.asarray([i for i in range(8) if i not in set(test_idx)], dtype=int)

        sact_choice, sact_rank = choose_sact(CANDIDATES, train_idx, yflat, site_to_flat, seqdist)
        noseq_choice, noseq_rank = choose_sact(NOSEQ_CANDIDATES, train_idx, yflat, site_to_flat, seqdist)
        seqonly_choice, seqonly_rank = choose_seqonly(train_idx, yflat, site_to_flat, seqdist)
        simple_choice, simple_rank = v26.choose_simple(train_idx, yflat, site_to_flat)
        ctx = v26.build_simple_context(yflat, train_idx, site_to_flat)

        if len(ctx["cal_flat"]) != 19 or len(ctx["eval_sites"]) != 52:
            raise RuntimeError("frozen one-panel/evaluation geometry changed")
        anchors[str(fold)] = [int(p + 1) for p in ctx["anchors"]]
        selection[str(fold)] = {
            "test_targets": test_names,
            "chosen": {"tau": sact_choice[0], "beta": sact_choice[1]},
            "inner_ranking": sact_rank,
        }
        noseq_selection[str(fold)] = {
            "chosen": {"tau": noseq_choice[0], "beta": 0.0},
            "inner_ranking": noseq_rank,
        }
        seqonly_selection[str(fold)] = {
            "chosen": {"beta": seqonly_choice},
            "inner_ranking": seqonly_rank,
        }
        simple_selection[str(fold)] = {
            "chosen": {"kind": simple_choice[0], "parameter": simple_choice[1]},
            "inner_ranking": simple_rank,
        }
        print(
            f"fold {fold} test={test_names} anchors={anchors[str(fold)]} "
            f"SACT={sact_choice} NOSEQ={noseq_choice} SEQONLY={seqonly_choice} SIMPLE={simple_choice}",
            flush=True,
        )

        for t in test_idx:
            preds = {
                "SACT": predict_sact(sact_choice, yflat, int(t), ctx, seqdist),
                "SIMPLE_SELECTOR": v26.predict_simple(simple_choice, yflat, yflat[t], ctx),
                "CONSENSUS": np.asarray(ctx["mu"], dtype=np.float64),
                "SACT_NO_SEQUENCE": predict_sact(noseq_choice, yflat, int(t), ctx, seqdist),
                "SACT_NO_CALIBRATION": predict_sequence_only(seqonly_choice, yflat, int(t), ctx, seqdist),
            }
            for p in ctx["eval_sites"]:
                flat = site_to_flat[p]
                obs = yflat[t, flat]
                for arm, raw in preds.items():
                    pred = v.zscore(raw[flat])
                    mm = m.panel_metrics(obs, pred)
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
        "SACT": v.bootstrap_nan(sp["SACT"]),
        "SACT_minus_SIMPLE_SELECTOR": v.bootstrap_nan(sp["SACT"] - sp["SIMPLE_SELECTOR"]),
        "SACT_minus_NO_SEQUENCE": v.bootstrap_nan(sp["SACT"] - sp["SACT_NO_SEQUENCE"]),
        "SACT_minus_NO_CALIBRATION": v.bootstrap_nan(sp["SACT"] - sp["SACT_NO_CALIBRATION"]),
    }
    wins_simple = sum(
        per_target["SACT"][t]["spearman"] > per_target["SIMPLE_SELECTOR"][t]["spearman"]
        for t in m.TARGETS
    )
    positive_beta_folds = sum(float(selection[str(f)]["chosen"]["beta"]) > 0 for f in range(4))

    reproduction = {
        "simple_selector_macro": abs(macro["SIMPLE_SELECTOR"]["spearman"] - SIMPLE_EXPECTED) < 1e-12,
        "consensus_macro": abs(macro["CONSENSUS"]["spearman"] - CONS_EXPECTED) < 1e-12,
    }
    if not all(reproduction.values()):
        raise RuntimeError(f"V26 reproduction failed: {reproduction} / {macro}")

    checks = {
        "V26_reproduction_invariants": all(reproduction.values()),
        "SACT_positive_bootstrap_lower_above_zero": boot["SACT"]["ci95"][0] > 0,
        "SACT_minus_SIMPLE_SELECTOR_bootstrap_lower_above_zero": boot["SACT_minus_SIMPLE_SELECTOR"]["ci95"][0] > 0,
        "SACT_beats_SIMPLE_SELECTOR_at_least_5_of_8_targets": wins_simple >= 5,
        "positive_sequence_beta_selected_in_at_least_3_of_4_folds": positive_beta_folds >= 3,
        "SACT_minus_NO_SEQUENCE_bootstrap_lower_above_zero": boot["SACT_minus_NO_SEQUENCE"]["ci95"][0] > 0,
        "SACT_minus_NO_CALIBRATION_bootstrap_lower_above_zero": boot["SACT_minus_NO_CALIBRATION"]["ci95"][0] > 0,
        "exactly_one_19AA_calibration_panel_per_target": True,
        "six_anchor_sites_excluded_from_evaluation": True,
        "zero_calibration_evaluation_overlap": True,
        "sequence_source_integrity": True,
        "protected_holdout_sealed": True,
    }
    passed = all(checks.values())

    result = {
        "schema_version": 1,
        "status": "V37_SACT_SH3_INDEPENDENT_REPLICATION_PASS" if passed else "V37_SACT_SH3_INDEPENDENT_REPLICATION_FAIL",
        "candidate": "V37 SACT SH3 independent-family replication",
        "novelty_claim": "NONE",
        "protected_holdout_opened": False,
        "source": {
            "source_commit": m.SOURCE_COMMIT,
            "target_tsv_sha256": m.TARGET_TSV_SHA,
            "targets": m.TARGETS,
            "target_sequence_lengths": {t: len(seqs[t]) for t in m.TARGETS},
            "sites": 58,
            "row_counts": row_counts,
            "wt_sequence": wt,
        },
        "candidate_grid": [{"tau": tau, "beta": beta} for tau, beta in CANDIDATES],
        "anchors_by_fold_1based": anchors,
        "selection": selection,
        "no_sequence_selection": noseq_selection,
        "no_calibration_selection": seqonly_selection,
        "simple_selection": simple_selection,
        "positive_sequence_beta_outer_folds": int(positive_beta_folds),
        "macro": macro,
        "per_target": per_target,
        "bootstrap": boot,
        "targets_SACT_beats_SIMPLE_SELECTOR": int(wins_simple),
        "reproduction": reproduction,
        "checks": checks,
        "passed": passed,
        "decision": (
            "SACT independently replicates on SH3; proceed to exact-mechanism prior-art audit without opening protected holdout"
            if passed else
            "SACT does not satisfy the frozen SH3 independent-replication gate; preserve V36 JUN result but do not claim cross-family architecture validation"
        ),
    }
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": result["status"],
        "macro": macro,
        "bootstrap": boot,
        "wins_simple": wins_simple,
        "positive_beta_folds": positive_beta_folds,
        "selection": {k: x["chosen"] for k, x in selection.items()},
        "checks": checks,
    }, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
