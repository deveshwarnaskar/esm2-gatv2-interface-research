#!/usr/bin/env python3
"""Frozen performance-only rank-transfer challenge on benign JUN and SH3 data."""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import platform
import sys
import types
from pathlib import Path

import numpy as np
import scipy
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))
from interface_esm.rank_sibling_transfer import percentile_ranks, rank_profiles, transfer_candidates


def module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    obj = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj


jun = module("rank_challenge_jun", ROOT / "audit_sources/v35_v36/experiments/run_v36_sact_jun.py")
sh3 = module("rank_challenge_sh3", ROOT / "research/exact_sact_sh3_20261010/run.py")
RAW_TAUS = (0.1, 1., 10., 100.)
RANK_TAUS = (0.001, 0.01, 0.1, 1.)
BETAS = (0., 0.5, 1., 2., 4., 8., 16.)
ARMS = {
    "SACT_RAW": (False, False, RAW_TAUS, BETAS),
    "MATCHED_NO_SEQUENCE": (False, False, RAW_TAUS, (0.,)),
    "RANK_DISTANCE": (True, False, RANK_TAUS, BETAS),
    "RANK_AGGREGATION": (False, True, RAW_TAUS, BETAS),
    "RANK_BOTH": (True, True, RANK_TAUS, BETAS),
    "RANK_BOTH_NO_SEQUENCE": (True, True, RANK_TAUS, (0.,)),
}
REPEATS = 20000
SEED = 20261010


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dependency_paths():
    paths = {"src/interface_esm/rank_sibling_transfer.py", "research/rank_transfer_20261010/run.py",
             "tests/test_rank_sibling_transfer.py", "docs/RANK_TRANSFER_CHALLENGE_FREEZE_20261010.md",
             "research/exact_sact_sh3_20261010/dms_source_hashes.json",
             "research/exact_sact_sh3_20261010/partner_sequences.tsv",
             "research/exact_sact_sh3_20261010/sequence_versions.json",
             "audit_sources/v35_v36/v31_result.json"}
    seen = set()
    def visit(obj):
        if id(obj) in seen:
            return
        seen.add(id(obj))
        path = getattr(obj, "__file__", None)
        if not path:
            return
        try:
            rel = Path(path).resolve().relative_to(ROOT)
        except ValueError:
            return
        if Path(path).is_file():
            paths.add(str(rel))
        for value in vars(obj).values():
            if isinstance(value, types.ModuleType):
                visit(value)
    visit(jun)
    visit(sh3)
    return sorted(paths)


def load_inputs(args):
    sources = {}
    for name, path, expected in (
        ("jun_workbook", args.jun_workbook, "05a1bb524290bd5f9c85c3cb6db6654f831b7207e397feca7fdd2cbf59b7f236"),
        ("jun_partner_table", args.jun_partners, "681c0b921564964edd05b3fcfcd04260784908d725593bdfcc722cd2c05fa2da"),
    ):
        actual = sha(path)
        if actual != expected:
            raise RuntimeError("Source integrity failure: " + name)
        sources[name] = {"sha256": actual, "bytes": Path(path).stat().st_size}
    seqs, wt, names, keys, values, nall = jun.j.load_jun_panels(args.jun_workbook, args.jun_partners)
    Y = np.asarray(values.T, dtype=np.float64)
    if len(names) != 52 or len(keys) != 294 or Y.shape != (52, 294):
        raise RuntimeError("JUN cohort mismatch")
    D = jun.sequence_distance_matrix(names, seqs)
    sy, layout, sd, counts = sh3.inputs(args.sh3_dir)
    if sy.shape != (8, 1102):
        raise RuntimeError("SH3 cohort mismatch")
    for row in json.loads((ROOT / "research/exact_sact_sh3_20261010/dms_source_hashes.json").read_text()):
        sources["sh3/" + row["file"]] = {"sha256": row["sha256"], "bytes": (Path(args.sh3_dir) / row["file"]).stat().st_size}
    admission = {"sources": sources, "jun": {"partners": names, "mutations": 294,
        "cohort_sha256": hashlib.sha256(json.dumps(keys, separators=(",", ":")).encode()).hexdigest()},
        "sh3": {"partners": sh3.m.TARGETS, "mutations": 1102, "positions": 58,
                "sequence_sha256": sh3.SEQ_SHA, "source_rows": counts},
        "frozen_file_sha256": {p: sha(ROOT / p) for p in dependency_paths()},
        "protected_holdout_opened": False, "outer_scoring_performed": False}
    return {"JUN": (Y, D, names, None), "SH3": (sy, sd, sh3.m.TARGETS, layout)}, admission


def context(family, Y, source, layout):
    if family == "JUN":
        c = jun.v25.simple_context(Y, source)
        return c, np.asarray(c["anchors"], int), np.asarray(c["eval_idx"], int), None
    c = sh3.v26.build_simple_context(Y, source, layout)
    groups = [np.asarray(layout[p], int) for p in c["eval_sites"]]
    return c, np.asarray(c["cal_flat"], int), np.concatenate(groups), groups


def batch_spearman(obs, predictions):
    """Equivalent average-tie correlation, zero for a constant panel."""
    a = rankdata(np.asarray(obs), axis=-1)
    b = rankdata(np.asarray(predictions), axis=-1)
    a = a - a.mean(axis=-1, keepdims=True)
    b = b - b.mean(axis=-1, keepdims=True)
    denom = np.sqrt(np.sum(a * a, axis=-1) * np.sum(b * b, axis=-1))
    return np.divide(np.sum(a * b, axis=-1), denom, out=np.zeros_like(denom, dtype=float), where=denom > 0)


def candidates(arm):
    return [(t, b) for t in ARMS[arm][2] for b in ARMS[arm][3]]


def choose_all(family, Y, D, train, layout):
    sums = {a: np.zeros(len(candidates(a))) for a in ARMS}
    for held in train:
        source = [s for s in train if s != held]
        ctx, cal, query, query_groups = context(family, Y, source, layout)
        for arm, (rc, ra, _, _) in ARMS.items():
            p, _ = transfer_candidates(Y[source], cal, Y[held, cal], D[held, source], candidates(arm),
                rank_calibration=rc, rank_aggregation=ra, groups=layout)
            if family == "JUN":
                vals = batch_spearman(Y[held, query], p[:, query])
            else:
                qi = np.asarray(query_groups)
                vals = batch_spearman(Y[held, qi], p[:, qi]).mean(axis=1)
            sums[arm] += vals
    result = {}
    for arm, values in sums.items():
        scores = values / len(train)
        # Same ascending candidate order as original; first candidate wins ties.
        chosen = int(np.argmax(scores))
        result[arm] = {"chosen": list(candidates(arm)[chosen]), "inner_scores": scores.tolist(),
                       "candidate_order": [list(c) for c in candidates(arm)]}
    return result


def bootstrap(values):
    x = np.asarray(values, float)
    if x.ndim != 1 or not np.isfinite(x).all():
        raise ValueError("Require finite partner means")
    draws = np.random.default_rng(SEED).integers(0, len(x), size=(REPEATS, len(x)))
    b = x[draws].mean(axis=1)
    return {"mean": float(x.mean()), "ci95": np.quantile(b, [.025, .975]).tolist(),
            "repeats": REPEATS, "seed": SEED, "unit": "held-out partner"}


def measure(family, obs, pred, query, query_groups):
    if family == "JUN":
        o, p = obs[query], pred[query]
        top = lambda x: set(np.argsort(x)[-10:].tolist())
        return {"spearman": float(batch_spearman(o, p)),
                "top10_overlap": len(top(o) & top(p)) / 10.,
                "rank_rmse": float(np.sqrt(np.mean((percentile_ranks(o) - percentile_ranks(p)) ** 2)))}
    rows = [sh3.m.panel_metrics(obs[g], sh3.v26.v.zscore(pred[g])) for g in query_groups]
    return {q: float(np.mean([r[q] for r in rows])) for q in ("spearman", "top1", "top3")}


def evaluate(family, Y, D, names, layout):
    selections, access = {}, []
    all_arms = list(ARMS) + ["BORDA_CONSENSUS", "CONSENSUS", "SIMPLE_SELECTOR"]
    per = {a: {} for a in all_arms}
    folds = [[i for i in range(52) if i % 6 == f] for f in range(6)] if family == "JUN" else [
        [names.index(t) for t in sh3.m.FOLDS[f]] for f in range(4)]
    locked = json.loads((ROOT / "audit_sources/v35_v36/v31_result.json").read_text()) if family == "JUN" else None
    for fold, held_partners in enumerate(folds):
        train = [s for s in range(len(names)) if s not in held_partners]
        ctx, cal, query, query_groups = context(family, Y, train, layout)
        budget, nq = (12, 282) if family == "JUN" else (19, 988)
        if len(cal) != budget or len(query) != nq or set(cal) & set(query) or set(train) & set(held_partners):
            raise RuntimeError("Frozen access violation")
        choices = choose_all(family, Y, D, train, layout)
        simple = jun.locked_choices(locked, fold)[1] if family == "JUN" else sh3.v26.choose_simple(train, Y, layout)[0]
        choices["SIMPLE_SELECTOR"] = {"chosen": list(simple)}
        selections[str(fold)] = choices
        access.append({"fold": fold, "source_partners": [names[s] for s in train],
                       "held_partners": [names[s] for s in held_partners],
                       "calibration_indices": cal.tolist(), "query_indices": query.tolist()})
        print(f"{family} fold {fold}: inner selection complete", flush=True)
        for held in held_partners:
            preds = {}
            for arm, (rc, ra, _, _) in ARMS.items():
                p, _ = transfer_candidates(Y[train], cal, Y[held, cal], D[held, train], [choices[arm]["chosen"]],
                    rank_calibration=rc, rank_aggregation=ra, groups=layout)
                preds[arm] = p[0]
            preds["BORDA_CONSENSUS"] = rank_profiles(Y[train], layout).mean(axis=0)
            preds["CONSENSUS"] = Y[train].mean(axis=0)
            # Build a calibration-only vector for legacy baseline API.
            support_only = np.full(Y.shape[1], np.nan)
            support_only[cal] = Y[held, cal]
            funcs = jun.v25 if family == "JUN" else sh3.v26
            preds["SIMPLE_SELECTOR"] = funcs.predict_simple(simple, Y, support_only, ctx)
            for arm, p in preds.items():
                per[arm][names[held]] = measure(family, Y[held], p, query, query_groups)
    metrics = list(per[all_arms[0]][names[0]])
    macro = {a: {q: float(np.mean([per[a][n][q] for n in names])) for q in metrics} for a in all_arms}
    metric_boot = {a: {q: bootstrap([per[a][n][q] for n in names]) for q in metrics} for a in all_arms}
    sp = {a: np.array([per[a][n]["spearman"] for n in names]) for a in all_arms}
    contrast = {a: bootstrap(sp["RANK_BOTH"] - sp[a]) for a in all_arms if a != "RANK_BOTH"}
    wins = {a: int(np.sum(sp["RANK_BOTH"] > sp[a])) for a in contrast}
    expected = {"SACT_RAW": .6309003078546662, "MATCHED_NO_SEQUENCE": .61280666862406,
                "SIMPLE_SELECTOR": .6152611201673314, "CONSENSUS": .6127009801504468} if family == "JUN" else {
                "SACT_RAW": .769551282051282, "MATCHED_NO_SEQUENCE": .7705128205128204,
                "SIMPLE_SELECTOR": .7661099865047234, "CONSENSUS": .7576501349527665}
    errors = {a: abs(macro[a]["spearman"] - target) for a, target in expected.items()}
    reproduction = all(e < 1e-12 for e in errors.values())
    if family == "JUN":
        b = contrast["SACT_RAW"]
        checks = {"gain_at_least_0_005_over_SACT": b["mean"] >= .005,
                  "positive_paired_lower_over_SACT": b["ci95"][0] > 0,
                  "at_least_31_of_52_SACT_wins": wins["SACT_RAW"] >= 31,
                  "top10_no_more_than_0_02_loss": macro["RANK_BOTH"]["top10_overlap"] >= macro["SACT_RAW"]["top10_overlap"] - .02}
    else:
        b = contrast["MATCHED_NO_SEQUENCE"]
        checks = {"noninferiority_lower_above_minus_0_01_vs_strong_raw_control": b["ci95"][0] > -.01,
                  "top1_no_more_than_0_02_loss": macro["RANK_BOTH"]["top1"] >= macro["MATCHED_NO_SEQUENCE"]["top1"] - .02}
    checks.update({"positive_absolute_lower": metric_boot["RANK_BOTH"]["spearman"]["ci95"][0] > 0,
                   "baseline_reproduction": reproduction, "measured_disjoint_access": True})
    return {"status": "PASS" if all(checks.values()) else "FAIL", "checks": checks, "macro": macro,
            "metric_bootstrap": metric_boot, "spearman_contrasts": contrast, "wins": wins,
            "baseline_errors": errors, "per_partner": per, "selection": selections, "access": access}


def main():
    ap = argparse.ArgumentParser()
    for key in ("jun-workbook", "jun-partners", "sh3-dir", "output"):
        ap.add_argument("--" + key, required=True)
    ap.add_argument("--prepare-only", action="store_true")
    ap.add_argument("--freeze-commit")
    args = ap.parse_args()
    out = Path(args.output)
    if out.exists():
        raise FileExistsError("Refuse to overwrite an experiment outcome")
    datasets, admission = load_inputs(args)
    out.parent.mkdir(parents=True, exist_ok=True)
    if args.prepare_only:
        out.write_text(json.dumps(admission, indent=2) + "\n")
        print("QC complete; no outer scores computed", flush=True)
        return
    if not args.freeze_commit or len(args.freeze_commit) != 40:
        raise RuntimeError("Require already pushed freeze commit")
    verification = json.loads((HERE / "pre_scoring_remote_verification.json").read_text())
    if verification.get("freeze_commit") != args.freeze_commit or verification.get("passed") is not True:
        raise RuntimeError("Remote freeze verification missing")
    pinned = json.loads((HERE / "data_admission.json").read_text())
    if admission != pinned:
        raise RuntimeError("Frozen inputs or implementation changed")
    result = {"freeze_commit": args.freeze_commit, "operator_novelty": "NONE",
              "fresh_independent_confirmation": False, "prior_family_scores_known": True,
              "protected_holdout_opened": False, "probability_interface_empirical_validation": "NOT_ESTABLISHED",
              "runtime": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__}}
    try:
        for family, (Y, D, names, layout) in datasets.items():
            result[family] = evaluate(family, Y, D, names, layout)
        integrity = all(result[f]["checks"]["baseline_reproduction"] for f in datasets)
        result["status"] = "RANK_TRANSFER_DEVELOPMENT_UPGRADE_PASS" if all(result[f]["status"] == "PASS" for f in datasets) else "RANK_TRANSFER_DEVELOPMENT_UPGRADE_FAIL"
        if not integrity:
            result["status"] = "RANK_TRANSFER_BASELINE_REPRODUCTION_ABORT"
    except Exception as error:
        result["status"] = "RANK_TRANSFER_EXECUTION_ABORT"
        result["error"] = repr(error)
        out.write_text(json.dumps(result, indent=2) + "\n")
        raise
    out.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"status": result["status"], **{f: {k: result[f][k] for k in ("status", "macro", "checks", "spearman_contrasts", "wins")} for f in datasets}}, indent=2), flush=True)


if __name__ == "__main__":
    main()
