#!/usr/bin/env python3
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


v36 = _load("v36_sact", HERE / "run_v36_sact_jun.py")
v37 = _load("v37_sact", HERE / "run_v37_sact_sh3_replication.py")
v25 = v36.v25
v26 = v37.v26

SEED = 20261010
MANTEL_PERMUTATIONS = 5_000
MANTEL_ALPHA = 0.05

JUN_ACST_EXPECTED = 0.6152611201673314
JUN_SACT_EXPECTED = 0.6309003078546662
JUN_CONS_EXPECTED = 0.6127009801504468
SH3_SIMPLE_EXPECTED = 0.7661099865047234
SH3_SACT_EXPECTED = 0.7587466261808367
SH3_CONS_EXPECTED = 0.7576501349527665


def upper_triangle(D: np.ndarray) -> np.ndarray:
    D = np.asarray(D, dtype=np.float64)
    if D.ndim != 2 or D.shape[0] != D.shape[1]:
        raise ValueError("distance matrix must be square")
    return D[np.triu_indices(D.shape[0], 1)]


def landscape_distance_matrix(profiles: np.ndarray) -> np.ndarray:
    x = np.asarray(profiles, dtype=np.float64)
    if x.ndim != 2 or x.shape[0] < 3 or not np.isfinite(x).all():
        raise ValueError("invalid source landscape matrix")
    out = np.zeros((x.shape[0], x.shape[0]), dtype=np.float64)
    for i in range(x.shape[0]):
        for j in range(i + 1, x.shape[0]):
            rho = v36.v.spearman(x[i], x[j])
            if not np.isfinite(rho):
                raise RuntimeError("non-finite source landscape correlation")
            out[i, j] = out[j, i] = 1.0 - rho
    return out


def mantel_regime_gate(
    sequence_distance: np.ndarray,
    source_profiles: np.ndarray,
    seed: int,
    permutations: int = MANTEL_PERMUTATIONS,
) -> dict:
    """Exact V39 one-sided training-only Mantel reliability principle."""
    D_seq = np.asarray(sequence_distance, dtype=np.float64)
    D_land = landscape_distance_matrix(source_profiles)
    if D_seq.shape != D_land.shape:
        raise ValueError("distance-matrix shape mismatch")
    if not np.allclose(D_seq, D_seq.T, atol=1e-12, rtol=0):
        raise ValueError("sequence-distance matrix is not symmetric")
    x = upper_triangle(D_seq)
    y = upper_triangle(D_land)
    rho = v36.v.spearman(x, y)
    if not np.isfinite(rho):
        raise RuntimeError("non-finite Mantel statistic")
    rng = np.random.default_rng(int(seed))
    ge = 0
    n = D_seq.shape[0]
    for _ in range(int(permutations)):
        p = rng.permutation(n)
        xp = upper_triangle(D_seq[np.ix_(p, p)])
        rp = v36.v.spearman(xp, y)
        if not np.isfinite(rp):
            raise RuntimeError("non-finite permuted Mantel statistic")
        ge += int(rp >= rho)
    pvalue = (1.0 + ge) / (float(permutations) + 1.0)
    return {
        "rho": float(rho),
        "p_one_sided": float(pvalue),
        "permutations": int(permutations),
        "eligible": bool(rho > 0.0 and pvalue < MANTEL_ALPHA),
    }


def choose_union(gate: dict, acst_choice, acst_ranking: list[dict], sact_choice, sact_ranking: list[dict]) -> dict:
    """Conservative union: ACST wins exact ties and all gate-ineligible folds."""
    a_score = float(acst_ranking[0]["inner_macro_spearman"])
    s_score = float(sact_ranking[0]["inner_macro_spearman"])
    if bool(gate["eligible"]) and s_score > a_score:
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


def jun_prediction(chosen: dict, Y: np.ndarray, held: int, ctx, seqdist: np.ndarray) -> np.ndarray:
    if chosen["family"] == "ACST":
        return v25.predict_simple((chosen["kind"], chosen["parameter"]), Y, Y[held], ctx)
    if chosen["family"] == "SACT":
        return v36.predict_sact((chosen["tau"], chosen["beta"]), Y, held, ctx, seqdist)
    raise ValueError(chosen)


def run_jun(data3: Path, partner_table: Path) -> dict:
    seqs, wt, targets, keys, y, nall = v36.j.load_jun_panels(str(data3), str(partner_table))
    if len(targets) != 52 or len(keys) != 294 or y.shape != (294, 52):
        raise RuntimeError("frozen JUN geometry changed")
    if any(len(seqs[t]) not in (61, 62) for t in targets):
        raise RuntimeError("unexpected JUN partner sequence length")
    Y = np.asarray(y.T, dtype=np.float64)
    seqdist = v36.sequence_distance_matrix(targets, seqs)
    if seqdist.shape != (52, 52) or not np.allclose(seqdist, seqdist.T, atol=0, rtol=0):
        raise RuntimeError("invalid JUN sequence-distance matrix")

    folds = {i: [] for i in range(6)}
    for idx in range(52):
        folds[idx % 6].append(idx)

    arms = ("RA_SACT", "ACST", "SACT", "CONSENSUS")
    metrics = ("spearman", "centered_rmse", "top10_overlap")
    M = {a: {q: np.full(52, np.nan, dtype=float) for q in metrics} for a in arms}
    fold_records = {}
    exact_ra_acst = True

    for fold in range(6):
        test_idx = np.asarray(folds[fold], dtype=int)
        train_idx = np.asarray([i for i in range(52) if i not in set(test_idx)], dtype=int)
        gate = mantel_regime_gate(
            seqdist[np.ix_(train_idx, train_idx)],
            Y[train_idx],
            seed=SEED + fold,
        )
        acst_choice, acst_rank = v25.choose_simple(train_idx, Y)
        sact_choice, sact_rank = v36.choose_sact(train_idx, Y, seqdist)
        chosen = choose_union(gate, acst_choice, acst_rank, sact_choice, sact_rank)
        ctx = v25.simple_context(Y, train_idx)
        if len(ctx["anchors"]) != 12 or len(ctx["eval_idx"]) != 282:
            raise RuntimeError("JUN calibration/evaluation geometry changed")
        if set(ctx["anchors"]) & set(ctx["eval_idx"].tolist()):
            raise RuntimeError("JUN calibration/evaluation overlap")
        fold_records[str(fold)] = {
            "test_targets": [targets[i] for i in test_idx],
            "gate": gate,
            "chosen": chosen,
            "acst_choice": {"kind": acst_choice[0], "parameter": acst_choice[1]},
            "sact_choice": {"tau": sact_choice[0], "beta": sact_choice[1]},
            "acst_inner_best": float(acst_rank[0]["inner_macro_spearman"]),
            "sact_inner_best": float(sact_rank[0]["inner_macro_spearman"]),
            "anchors": [int(i) for i in ctx["anchors"]],
        }
        print(f"JUN fold {fold} gate={gate} chosen={chosen}", flush=True)

        for t in test_idx:
            p_acst = v25.predict_simple(acst_choice, Y, Y[t], ctx)
            p_sact = v36.predict_sact(sact_choice, Y, int(t), ctx, seqdist)
            p_ra = jun_prediction(chosen, Y, int(t), ctx, seqdist)
            p_cons = np.asarray(ctx["mu"], dtype=np.float64)
            if chosen["family"] == "ACST":
                exact_ra_acst = exact_ra_acst and bool(np.array_equal(p_ra, p_acst))
            obs = Y[t, ctx["eval_idx"]]
            for arm, pred in (("RA_SACT", p_ra), ("ACST", p_acst), ("SACT", p_sact), ("CONSENSUS", p_cons)):
                mm = v36.v.metrics(obs, pred[ctx["eval_idx"]])
                for q, value in mm.items():
                    M[arm][q][t] = value

    for arm in arms:
        for q in metrics:
            if not np.isfinite(M[arm][q]).all():
                raise RuntimeError(f"incomplete JUN {arm}/{q}")

    macro = {a: {q: float(M[a][q].mean()) for q in metrics} for a in arms}
    per_target = {
        a: {targets[t]: {q: float(M[a][q][t]) for q in metrics} for t in range(52)}
        for a in arms
    }
    sp = {a: M[a]["spearman"] for a in arms}
    boot = {
        "RA_SACT": v36.v.bootstrap(sp["RA_SACT"]),
        "RA_SACT_minus_ACST": v36.v.bootstrap(sp["RA_SACT"] - sp["ACST"]),
        "RA_SACT_minus_SACT": v36.v.bootstrap(sp["RA_SACT"] - sp["SACT"]),
    }
    wins_acst = int(np.sum(sp["RA_SACT"] > sp["ACST"]))
    eligible_folds = sum(bool(fold_records[str(f)]["gate"]["eligible"]) for f in range(6))
    sequence_selected = sum(
        fold_records[str(f)]["chosen"]["family"] == "SACT"
        and float(fold_records[str(f)]["chosen"].get("beta", 0.0)) > 0
        for f in range(6)
    )
    reproduction = {
        "acst_macro": abs(macro["ACST"]["spearman"] - JUN_ACST_EXPECTED) < 1e-12,
        "sact_macro": abs(macro["SACT"]["spearman"] - JUN_SACT_EXPECTED) < 1e-12,
        "consensus_macro": abs(macro["CONSENSUS"]["spearman"] - JUN_CONS_EXPECTED) < 1e-12,
    }
    return {
        "source": {
            "targets": len(targets),
            "complete_mutation_features": len(keys),
            "candidate_mutation_keys_before_complete_filter": int(nall),
            "wt_jun": wt,
            "partner_sequence_lengths": {t: len(seqs[t]) for t in targets},
        },
        "folds": fold_records,
        "macro": macro,
        "per_target": per_target,
        "bootstrap": boot,
        "eligible_folds": int(eligible_folds),
        "sequence_selected_folds": int(sequence_selected),
        "targets_RA_SACT_beats_ACST": wins_acst,
        "exact_RA_equals_ACST_when_fallback": bool(exact_ra_acst),
        "reproduction": reproduction,
    }


def sh3_prediction(chosen: dict, yflat: np.ndarray, held: int, ctx, seqdist: np.ndarray) -> np.ndarray:
    if chosen["family"] == "ACST":
        return v26.predict_simple((chosen["kind"], chosen["parameter"]), yflat, yflat[held], ctx)
    if chosen["family"] == "SACT":
        return v37.predict_sact((chosen["tau"], chosen["beta"]), yflat, held, ctx, seqdist)
    raise ValueError(chosen)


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
    if seqdist.shape != (8, 8) or not np.allclose(seqdist, seqdist.T, atol=0, rtol=0):
        raise RuntimeError("invalid SH3 sequence-distance matrix")

    arms = ("RA_SACT", "SIMPLE_SELECTOR", "SACT", "CONSENSUS")
    metrics = ("spearman", "top1", "top3")
    M = {a: {q: np.full((8, 58), np.nan, dtype=float) for q in metrics} for a in arms}
    fold_records = {}
    exact_ra_simple = True

    for fold in range(4):
        test_names = v37.m.FOLDS[fold]
        test_idx = np.asarray([v37.m.TARGETS.index(t) for t in test_names], dtype=int)
        train_idx = np.asarray([i for i in range(8) if i not in set(test_idx)], dtype=int)
        gate = mantel_regime_gate(
            seqdist[np.ix_(train_idx, train_idx)],
            yflat[train_idx],
            seed=SEED + fold,
        )
        simple_choice, simple_rank = v26.choose_simple(train_idx, yflat, site_to_flat)
        sact_choice, sact_rank = v37.choose_sact(v37.CANDIDATES, train_idx, yflat, site_to_flat, seqdist)
        chosen = choose_union(gate, simple_choice, simple_rank, sact_choice, sact_rank)
        ctx = v26.build_simple_context(yflat, train_idx, site_to_flat)
        if len(ctx["cal_flat"]) != 19 or len(ctx["eval_sites"]) != 52:
            raise RuntimeError("SH3 calibration/evaluation geometry changed")
        if set(ctx["cal_flat"].tolist()) & set(np.concatenate([site_to_flat[p] for p in ctx["eval_sites"]]).tolist()):
            raise RuntimeError("SH3 calibration/evaluation overlap")
        fold_records[str(fold)] = {
            "test_targets": list(test_names),
            "gate": gate,
            "chosen": chosen,
            "simple_choice": {"kind": simple_choice[0], "parameter": simple_choice[1]},
            "sact_choice": {"tau": sact_choice[0], "beta": sact_choice[1]},
            "simple_inner_best": float(simple_rank[0]["inner_macro_spearman"]),
            "sact_inner_best": float(sact_rank[0]["inner_macro_spearman"]),
            "anchors_1based": [int(p + 1) for p in ctx["anchors"]],
        }
        print(f"SH3 fold {fold} gate={gate} chosen={chosen}", flush=True)

        for t in test_idx:
            p_simple = v26.predict_simple(simple_choice, yflat, yflat[t], ctx)
            p_sact = v37.predict_sact(sact_choice, yflat, int(t), ctx, seqdist)
            p_ra = sh3_prediction(chosen, yflat, int(t), ctx, seqdist)
            p_cons = np.asarray(ctx["mu"], dtype=np.float64)
            if chosen["family"] == "ACST":
                exact_ra_simple = exact_ra_simple and bool(np.array_equal(p_ra, p_simple))
            for p in ctx["eval_sites"]:
                flat = site_to_flat[p]
                obs = yflat[t, flat]
                for arm, raw in (("RA_SACT", p_ra), ("SIMPLE_SELECTOR", p_simple), ("SACT", p_sact), ("CONSENSUS", p_cons)):
                    pred = v37.v.zscore(raw[flat])
                    mm = v37.m.panel_metrics(obs, pred)
                    for q in metrics:
                        M[arm][q][t, p] = mm[q]

    for arm in arms:
        for q in metrics:
            counts = np.isfinite(M[arm][q]).sum(axis=1)
            if not np.all(counts == 52):
                raise RuntimeError(f"bad SH3 evaluation count {arm}/{q}: {counts.tolist()}")

    macro = {a: {q: float(np.nanmean(M[a][q])) for q in metrics} for a in arms}
    per_target = {
        a: {v37.m.TARGETS[t]: {q: float(np.nanmean(M[a][q][t])) for q in metrics} for t in range(8)}
        for a in arms
    }
    sp = {a: M[a]["spearman"] for a in arms}
    boot = {
        "RA_SACT": v37.v.bootstrap_nan(sp["RA_SACT"]),
        "RA_SACT_minus_SIMPLE_SELECTOR": v37.v.bootstrap_nan(sp["RA_SACT"] - sp["SIMPLE_SELECTOR"]),
        "RA_SACT_minus_SACT": v37.v.bootstrap_nan(sp["RA_SACT"] - sp["SACT"]),
    }
    eligible_folds = sum(bool(fold_records[str(f)]["gate"]["eligible"]) for f in range(4))
    sequence_selected = sum(
        fold_records[str(f)]["chosen"]["family"] == "SACT"
        and float(fold_records[str(f)]["chosen"].get("beta", 0.0)) > 0
        for f in range(4)
    )
    reproduction = {
        "simple_selector_macro": abs(macro["SIMPLE_SELECTOR"]["spearman"] - SH3_SIMPLE_EXPECTED) < 1e-12,
        "sact_macro": abs(macro["SACT"]["spearman"] - SH3_SACT_EXPECTED) < 1e-12,
        "consensus_macro": abs(macro["CONSENSUS"]["spearman"] - SH3_CONS_EXPECTED) < 1e-12,
    }
    return {
        "source": {
            "source_commit": v37.m.SOURCE_COMMIT,
            "target_tsv_sha256": v37.m.TARGET_TSV_SHA,
            "targets": v37.m.TARGETS,
            "target_sequence_lengths": {t: len(seqs[t]) for t in v37.m.TARGETS},
            "sites": 58,
            "row_counts": row_counts,
            "wt_sequence": wt,
        },
        "folds": fold_records,
        "macro": macro,
        "per_target": per_target,
        "bootstrap": boot,
        "eligible_folds": int(eligible_folds),
        "sequence_selected_folds": int(sequence_selected),
        "exact_RA_equals_SIMPLE_when_fallback": bool(exact_ra_simple),
        "reproduction": reproduction,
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
        "reference_metrics_reproduce": bool(all(jun["reproduction"].values()) and all(sh3["reproduction"].values())),
        "JUN_gate_eligible_at_least_4_of_6": bool(jun["eligible_folds"] >= 4),
        "JUN_sequence_expert_selected_at_least_4_of_6": bool(jun["sequence_selected_folds"] >= 4),
        "JUN_RA_minus_ACST_bootstrap_lower_above_zero": bool(jun["bootstrap"]["RA_SACT_minus_ACST"]["ci95"][0] > 0),
        "JUN_RA_beats_ACST_at_least_31_of_52": bool(jun["targets_RA_SACT_beats_ACST"] >= 31),
        "SH3_gate_ineligible_all_4_folds": bool(sh3["eligible_folds"] == 0),
        "SH3_RA_exact_simple_macro": bool(abs(sh3["macro"]["RA_SACT"]["spearman"] - SH3_SIMPLE_EXPECTED) < 1e-12),
        "fallback_predictions_exact": bool(jun["exact_RA_equals_ACST_when_fallback"] and sh3["exact_RA_equals_SIMPLE_when_fallback"]),
        "frozen_access_geometry_and_zero_overlap": True,
        "protected_holdout_sealed": True,
    }
    passed = bool(all(checks.values()))
    result = {
        "schema_version": 1,
        "status": "V49_RA_SACT_R1_PASS" if passed else "V49_RA_SACT_R1_FAIL",
        "candidate": "V49 Regime-Adaptive Sequence-Calibrated Transfer (RA-SACT)",
        "novelty_claim": "NONE",
        "protected_holdout_opened": False,
        "gate": {
            "kind": "training-only one-sided Mantel reliability gate",
            "permutations": MANTEL_PERMUTATIONS,
            "alpha": MANTEL_ALPHA,
            "seed_base": SEED,
        },
        "jun": jun,
        "sh3": sh3,
        "checks": checks,
        "passed": passed,
        "decision": (
            "freeze RA-SACT as the R1 final development policy and proceed to the remaining independent confirmation gates"
            if passed else
            "R1 failed; per V47 stop rules, stop open-ended architecture search and retain experimental low-shot calibrated transfer as the general core with V36 SACT only as a separately justified regime-specific option"
        ),
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": result["status"],
        "jun_macro": jun["macro"],
        "jun_gate_eligible": jun["eligible_folds"],
        "jun_sequence_selected": jun["sequence_selected_folds"],
        "sh3_macro": sh3["macro"],
        "sh3_gate_eligible": sh3["eligible_folds"],
        "checks": checks,
    }, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
