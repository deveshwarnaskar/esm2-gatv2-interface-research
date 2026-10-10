#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
V49_PATH = HERE / "run_v49_regime_adaptive_selector.py"


def _load_v49():
    spec = importlib.util.spec_from_file_location("v49_raw", V49_PATH)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


v49 = _load_v49()

EXPECTED_SELECTION = {
    "0": {"kappa": 100.0, "beta": 0.0},
    "1": {"kappa": 10.0, "beta": 16.0},
    "2": {"kappa": 10.0, "beta": 0.0},
    "3": {"kappa": 100.0, "beta": 0.5},
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def historical_v37_weights(dcal: np.ndarray, dseq: np.ndarray, kappa: float, beta: float) -> np.ndarray:
    """Exact frozen V37 stress-test source-weight semantics."""
    return v49.v37.stable_softmax(-float(kappa) * np.asarray(dcal) - float(beta) * np.asarray(dseq))


def historical_v37_predict(candidate, yflat: np.ndarray, held_idx: int, ctx, seqdist: np.ndarray) -> np.ndarray:
    kappa, beta = map(float, candidate)
    held = np.asarray(yflat[int(held_idx)], dtype=np.float64)
    dcal = v49.v26.calibration_mse(yflat, held, ctx)
    src = np.asarray(ctx["src"], dtype=int)
    dseq = np.asarray(seqdist[int(held_idx), src], dtype=np.float64)
    w = historical_v37_weights(dcal, dseq, kappa, beta)
    pred = w @ np.asarray(yflat[src], dtype=np.float64)
    if pred.shape != (yflat.shape[1],) or not np.isfinite(pred).all():
        raise RuntimeError("invalid historical V37 prediction")
    return pred


def historical_v37_inner_score(candidate, train_idx, yflat, site_to_flat, seqdist) -> float:
    vals = []
    train = list(map(int, train_idx))
    for held in train:
        src = [x for x in train if x != held]
        ctx = v49.v26.build_simple_context(yflat, src, site_to_flat)
        pred = historical_v37_predict(candidate, yflat, held, ctx, seqdist)
        for p in ctx["eval_sites"]:
            flat = site_to_flat[p]
            vals.append(v49.v37.m.spearman(yflat[held, flat], pred[flat]))
    return float(np.mean(vals))


def choose_historical_v37(train_idx, yflat, site_to_flat, seqdist):
    scored = [
        (historical_v37_inner_score(c, train_idx, yflat, site_to_flat, seqdist), order, c)
        for order, c in enumerate(v49.v37.CANDIDATES)
    ]
    scored.sort(key=lambda x: (-x[0], x[1]))
    return scored[0][2], [
        {"kappa": float(c[0]), "beta": float(c[1]), "inner_macro_spearman": float(score)}
        for score, _, c in scored
    ]


def reproduce_historical_v37(dms_dir: Path, target_tsv: Path) -> dict:
    wt, y, row_counts = v49.v37.m.load_native_myo3_panels(str(dms_dir))
    expected_wt = "PKFEAAYDFPGSGSSSELPLKKGDIVFISRDEPSGWSLAKLLDGSKEGWVPTAYMTPYK"
    if wt != expected_wt:
        raise RuntimeError("unexpected frozen Myo3 WT")
    seqs = v49.v37.m.load_targets(str(target_tsv))
    if list(seqs) != v49.v37.m.TARGETS:
        raise RuntimeError("SH3 target sequence order mismatch")

    yflat, site_to_flat = v49.v26.flatten_y(y, wt)
    seqdist = v49.v37.sequence_distance_matrix(v49.v37.m.TARGETS, seqs)
    if seqdist.shape != (8, 8) or not np.allclose(seqdist, seqdist.T, atol=0, rtol=0):
        raise RuntimeError("invalid historical V37 sequence-distance matrix")

    spearman = np.full((8, 58), np.nan, dtype=float)
    selections = {}
    for fold in range(4):
        test_names = v49.v37.m.FOLDS[fold]
        test_idx = np.asarray([v49.v37.m.TARGETS.index(t) for t in test_names], dtype=int)
        train_idx = np.asarray([i for i in range(8) if i not in set(test_idx)], dtype=int)
        choice, ranking = choose_historical_v37(train_idx, yflat, site_to_flat, seqdist)
        ctx = v49.v26.build_simple_context(yflat, train_idx, site_to_flat)
        if len(ctx["cal_flat"]) != 19 or len(ctx["eval_sites"]) != 52:
            raise RuntimeError("historical V37 geometry changed")
        selections[str(fold)] = {
            "kappa": float(choice[0]),
            "beta": float(choice[1]),
            "inner_best": float(ranking[0]["inner_macro_spearman"]),
        }
        for t in test_idx:
            pred = historical_v37_predict(choice, yflat, int(t), ctx, seqdist)
            for p in ctx["eval_sites"]:
                flat = site_to_flat[p]
                obs = yflat[t, flat]
                z = v49.v37.v.zscore(pred[flat])
                spearman[t, p] = v49.v37.m.panel_metrics(obs, z)["spearman"]

    if not np.all(np.isfinite(spearman).sum(axis=1) == 52):
        raise RuntimeError("historical V37 evaluation count mismatch")
    macro = float(np.nanmean(spearman))
    selected = {
        fold: {"kappa": rec["kappa"], "beta": rec["beta"]}
        for fold, rec in selections.items()
    }
    selection_match = selected == EXPECTED_SELECTION
    metric_match = abs(macro - v49.SH3_SACT_EXPECTED) < 1e-12
    return {
        "macro_spearman": macro,
        "expected_macro_spearman": float(v49.SH3_SACT_EXPECTED),
        "metric_match_1e_12": bool(metric_match),
        "selection": selections,
        "expected_selection": EXPECTED_SELECTION,
        "selection_match": bool(selection_match),
        "target_tsv_sha256": v49.v37.m.TARGET_TSV_SHA,
        "row_counts": row_counts,
        "passed": bool(metric_match and selection_match),
    }


def finalize(raw_path: Path, dms_dir: Path, target_tsv: Path, output: Path) -> dict:
    raw_bytes = raw_path.read_bytes()
    raw = json.loads(raw_bytes)
    if raw.get("candidate") != "V49 Regime-Adaptive Sequence-Calibrated Transfer (RA-SACT)":
        raise RuntimeError("unexpected raw V49 candidate")
    if bool(raw.get("protected_holdout_opened")):
        raise RuntimeError("protected final holdout was opened")

    other_checks = {k: bool(v) for k, v in raw["checks"].items() if k != "reference_metrics_reproduce"}
    if not all(other_checks.values()):
        failed = [k for k, v in other_checks.items() if not v]
        raise RuntimeError(f"non-reference V49 checks failed; integrity repair cannot promote: {failed}")

    jun_repro = bool(all(raw["jun"]["reproduction"].values()))
    sh3_simple = bool(raw["sh3"]["reproduction"].get("simple_selector_macro"))
    sh3_cons = bool(raw["sh3"]["reproduction"].get("consensus_macro"))
    historical = reproduce_historical_v37(dms_dir, target_tsv)
    corrected_reference = bool(jun_repro and sh3_simple and sh3_cons and historical["passed"])

    final = json.loads(json.dumps(raw))
    defective = final["sh3"]["reproduction"].pop("sact_macro", None)
    final["sh3"]["reproduction"]["historical_v37_sact_macro"] = bool(historical["passed"])
    final["sh3"]["historical_v37_reference"] = historical
    final["checks"]["reference_metrics_reproduce"] = corrected_reference
    final["integrity_repair"] = {
        "kind": "historical V37 reference-reproduction bookkeeping repair",
        "raw_result_sha256": hashlib.sha256(raw_bytes).hexdigest(),
        "raw_runner_misused_v49_tau_sact_as_historical_v37_reference": defective is False,
        "candidate_predictions_changed": False,
        "gate_changed": False,
        "folds_or_budget_changed": False,
        "metrics_or_thresholds_changed": False,
        "protected_holdout_opened": False,
        "historical_v37_reproduced": bool(historical["passed"]),
    }
    final["passed"] = bool(all(final["checks"].values()))
    final["status"] = "V49_RA_SACT_R1_PASS" if final["passed"] else "V49_RA_SACT_R1_FAIL"
    final["decision"] = (
        "freeze RA-SACT as the R1 final development policy and proceed to the remaining independent confirmation gates"
        if final["passed"] else
        "R1 failed; per V47 stop rules, stop open-ended architecture search and retain experimental low-shot calibrated transfer as the general core with V36 SACT only as a separately justified regime-specific option"
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(final, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return final


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw-result", type=Path, required=True)
    ap.add_argument("--sh3-dms-dir", type=Path, required=True)
    ap.add_argument("--sh3-target-tsv", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    result = finalize(args.raw_result, args.sh3_dms_dir, args.sh3_target_tsv, args.output)
    print(json.dumps({
        "status": result["status"],
        "passed": result["passed"],
        "reference_metrics_reproduce": result["checks"]["reference_metrics_reproduce"],
        "historical_v37": result["sh3"]["historical_v37_reference"],
        "integrity_repair": result["integrity_repair"],
    }, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
