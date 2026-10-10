#!/usr/bin/env python3
"""One separately frozen, source-only SH3 calibration design challenge."""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import platform
import sys
from pathlib import Path

import numpy as np
import scipy

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))
from interface_esm.calibration_design import d_optimal_support, spread_support


def module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    obj = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj


previous = module("design_rank_reference", ROOT / "research/rank_transfer_20261010/run.py")
sh3 = previous.sh3
ARMS = ("FIXED_RAW_BETA0", "DOPT_RAW_BETA0", "SPREAD_RAW_BETA0")
TAUS = (0.1, 1., 10., 100.)
PRIOR_RESULT = "results/rank_transfer_20261010/result.json"


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dependency_paths():
    return sorted(set(previous.dependency_paths()) | {
        "src/interface_esm/calibration_design.py", "research/calibration_design_20261010/run.py",
        "tests/test_calibration_design.py", "docs/CALIBRATION_DESIGN_FREEZE_20261010.md", PRIOR_RESULT})


def context(x, source, layout):
    c = sh3.v26.build_simple_context(x, source, layout)
    groups = [np.asarray(layout[p], int) for p in c["eval_sites"]]
    anchors = [np.asarray(layout[p], int) for p in c["anchors"]]
    pool = np.concatenate(anchors)
    supports = {"FIXED_RAW_BETA0": np.asarray(c["cal_flat"], int),
                "DOPT_RAW_BETA0": d_optimal_support(x[source], pool, 19),
                "SPREAD_RAW_BETA0": spread_support(x[source], anchors, 19)}
    query = np.concatenate(groups)
    if len(pool) != 114 or len(groups) != 52 or len(query) != 988:
        raise RuntimeError("Frozen candidate/query geometry violation")
    for support in supports.values():
        if len(set(support.tolist())) != 19 or not set(support) <= set(pool) or set(support) & set(query):
            raise RuntimeError("Frozen 19-support disjointness violation")
    return c, groups, query, supports


def predict(x, source, support, target_support, tau):
    p, w = previous.transfer_candidates(x[source], support, target_support, np.zeros(len(source)),
        [(tau, 0.)], rank_calibration=False, rank_aggregation=False)
    return p[0], w[0]


def choose(x, train, layout):
    sums = {a: np.zeros(4) for a in ARMS}
    for held in train:
        source = [s for s in train if s != held]
        _, groups, _, supports = context(x, source, layout)
        qi = np.asarray(groups)
        for arm in ARMS:
            cal = supports[arm]
            p, _ = previous.transfer_candidates(x[source], cal, x[held, cal], np.zeros(len(source)),
                [(t, 0.) for t in TAUS], rank_calibration=False, rank_aggregation=False)
            sums[arm] += previous.batch_spearman(x[held, qi], p[:, qi]).mean(axis=1)
    return {a: {"tau": TAUS[int(np.argmax(sums[a]))],
                "inner_scores": (sums[a] / len(train)).tolist(), "tau_order": list(TAUS)} for a in ARMS}


def prepare(args):
    x, layout, _, counts = sh3.inputs(args.sh3_dir)
    if x.shape != (8, 1102):
        raise RuntimeError("SH3 input cohort mismatch")
    source = json.loads((ROOT / "research/exact_sact_sh3_20261010/dms_source_hashes.json").read_text())
    prior = json.loads((ROOT / PRIOR_RESULT).read_text())["SH3"]
    geometry = []
    for f in range(4):
        held = [sh3.m.TARGETS.index(t) for t in sh3.m.FOLDS[f]]
        train = [s for s in range(8) if s not in held]
        c, groups, q, supports = context(x, train, layout)
        old = prior["access"][f]
        if old["query_indices"] != q.tolist() or old["calibration_indices"] != supports["FIXED_RAW_BETA0"].tolist():
            raise RuntimeError("Existing evaluation cohort changed")
        geometry.append({"fold": f, "source_partners": [sh3.m.TARGETS[s] for s in train],
            "held_partners": [sh3.m.TARGETS[s] for s in held], "anchor_positions_zero_based": list(map(int, c["anchors"])),
            "query_indices": q.tolist(), "support_indices": {a: z.tolist() for a, z in supports.items()}})
    admission = {"sources": source, "sequence_sha256": sh3.SEQ_SHA, "source_rows": counts,
        "geometry": geometry, "frozen_file_sha256": {p: sha(ROOT / p) for p in dependency_paths()},
        "outer_scoring_performed": False, "protected_holdout_opened": False}
    return x, layout, admission


def evaluate(x, layout, admission):
    prior = json.loads((ROOT / PRIOR_RESULT).read_text())["SH3"]
    per = {a: {} for a in ARMS}
    selection, weights = {}, {}
    names = sh3.m.TARGETS
    for f in range(4):
        held = [names.index(t) for t in sh3.m.FOLDS[f]]
        train = [s for s in range(8) if s not in held]
        _, groups, query, supports = context(x, train, layout)
        choices = choose(x, train, layout)
        selection[str(f)] = choices
        print(f"SH3 fold {f}: source-only inner selection complete", flush=True)
        for h in held:
            weights[names[h]] = {}
            for arm in ARMS:
                cal = supports[arm]
                prediction, w = predict(x, train, cal, x[h, cal], choices[arm]["tau"])
                per[arm][names[h]] = previous.measure("SH3", x[h], prediction, query, groups)
                weights[names[h]][arm] = w.tolist()
    for arm, old in (("RANK_BOTH_PRIOR", "RANK_BOTH"), ("SIMPLE_SELECTOR_PRIOR", "SIMPLE_SELECTOR"), ("CONSENSUS_PRIOR", "CONSENSUS")):
        per[arm] = prior["per_partner"][old]
    metrics = ("spearman", "top1", "top3")
    macro = {a: {q: float(np.mean([per[a][n][q] for n in names])) for q in metrics} for a in per}
    boot = {a: {q: previous.bootstrap([per[a][n][q] for n in names]) for q in metrics} for a in per}
    sp = {a: np.array([per[a][n]["spearman"] for n in names]) for a in per}
    delta = {a: previous.bootstrap(sp["DOPT_RAW_BETA0"] - sp[a]) for a in per if a != "DOPT_RAW_BETA0"}
    wins = {a: int(np.sum(sp["DOPT_RAW_BETA0"] > sp[a])) for a in delta}
    errors = {n: {q: abs(per["FIXED_RAW_BETA0"][n][q] - prior["per_partner"]["MATCHED_NO_SEQUENCE"][n][q]) for q in metrics} for n in names}
    original_tau = {str(f): prior["selection"][str(f)]["MATCHED_NO_SEQUENCE"]["chosen"][0] for f in range(4)}
    fixed = delta["FIXED_RAW_BETA0"]
    rank = delta["RANK_BOTH_PRIOR"]
    checks = {"positive_absolute_lower": boot["DOPT_RAW_BETA0"]["spearman"]["ci95"][0] > 0,
        "mean_gain_at_least_0_005_over_fixed": fixed["mean"] >= .005,
        "positive_paired_lower_over_fixed": fixed["ci95"][0] > 0,
        "at_least_5_of_8_wins_over_fixed": wins["FIXED_RAW_BETA0"] >= 5,
        "positive_paired_lower_over_prior_rank": rank["ci95"][0] > 0,
        "at_least_5_of_8_wins_over_prior_rank": wins["RANK_BOTH_PRIOR"] >= 5,
        "top1_no_more_than_0_02_loss_vs_fixed": macro["DOPT_RAW_BETA0"]["top1"] >= macro["FIXED_RAW_BETA0"]["top1"] - .02,
        "fixed_baseline_reproduction": max(v for e in errors.values() for v in e.values()) < 1e-12,
        "fixed_inner_tau_reproduction": all(selection[str(f)]["FIXED_RAW_BETA0"]["tau"] == original_tau[str(f)] for f in range(4)),
        "same_query_positions_19_support_disjoint": True}
    return {"status": "PASS" if all(checks.values()) else "FAIL", "checks": checks,
        "macro": macro, "metric_bootstrap": boot, "spearman_contrasts": delta, "wins": wins,
        "per_partner": per, "baseline_errors": errors, "selection": selection,
        "source_weights": weights, "access": admission["geometry"]}


def main():
    ap = argparse.ArgumentParser()
    for key in ("sh3-dir", "output"):
        ap.add_argument("--" + key, required=True)
    ap.add_argument("--prepare-only", action="store_true")
    ap.add_argument("--freeze-commit")
    args = ap.parse_args()
    out = Path(args.output)
    if out.exists():
        raise FileExistsError("Refuse to overwrite an outcome")
    x, layout, admission = prepare(args)
    out.parent.mkdir(parents=True, exist_ok=True)
    if args.prepare_only:
        out.write_text(json.dumps(admission, indent=2) + "\n")
        print("Source-only support selection and QC complete; no outer scoring")
        return
    verification = json.loads((HERE / "pre_scoring_remote_verification.json").read_text())
    if not args.freeze_commit or verification.get("freeze_commit") != args.freeze_commit or verification.get("passed") is not True:
        raise RuntimeError("Require verified already-pushed freeze")
    if admission != json.loads((HERE / "data_admission.json").read_text()):
        raise RuntimeError("Frozen inputs or implementation changed")
    result = {"freeze_commit": args.freeze_commit, "operator_novelty": "NONE",
        "fresh_independent_confirmation": False, "prior_family_scores_known": True,
        "protected_holdout_opened": False, "mutation_budget": 19,
        "probability_interface_empirical_validation": "NOT_ESTABLISHED",
        "runtime": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__}}
    try:
        result["SH3"] = evaluate(x, layout, admission)
        result["status"] = "CALIBRATION_DESIGN_DEVELOPMENT_UPGRADE_" + result["SH3"]["status"]
        if not result["SH3"]["checks"]["fixed_baseline_reproduction"]:
            result["status"] = "CALIBRATION_DESIGN_BASELINE_REPRODUCTION_ABORT"
    except Exception as error:
        result["status"] = "CALIBRATION_DESIGN_EXECUTION_ABORT"
        result["error"] = repr(error)
        out.write_text(json.dumps(result, indent=2) + "\n")
        raise
    out.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"status": result["status"], **{k: result["SH3"][k] for k in ("macro", "checks", "spearman_contrasts", "wins")}}, indent=2))


if __name__ == "__main__":
    main()
