"""Apply the prospectively frozen successor mechanism continue/stop analysis."""
from __future__ import annotations

import argparse
import hashlib
import json
from collections import defaultdict
from pathlib import Path

import torch

ANALYSIS_CONFIG_SHA256 = None  # filled only after the pre-score freeze is committed
ARMS = ("no_cf", "counterfactual")
SEEDS = (7, 17, 27)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def canonical_json(value) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def component_rows(results: dict[tuple[str, int], dict], arm: str):
    by_example = defaultdict(dict)
    family_of = {}
    for seed in SEEDS:
        for row in results[(arm, seed)]["development"]:
            by_example[row["example_id"]][seed] = row
            family_of[row["example_id"]] = row["family_id"]
    if any(set(seed_rows) != set(SEEDS) for seed_rows in by_example.values()):
        raise ValueError("development examples are not complete across seeds")
    by_family = defaultdict(list)
    for example_id, seed_rows in by_example.items():
        averaged = {"example_id": example_id, "family_id": family_of[example_id]}
        for key in ("delta_pose", "native_utility", "wrong_utility", "null_utility", "target_identity_drop"):
            averaged[key] = sum(seed_rows[s][key] for s in SEEDS) / len(SEEDS)
        averaged["no_cross_edge_exact_zero"] = all(seed_rows[s]["no_cross_edge_exact_zero"] for s in SEEDS)
        by_family[averaged["family_id"]].append(averaged)
    components = []
    for family_id in sorted(by_family):
        rows = by_family[family_id]
        comp = {"family_id": family_id, "n_complexes": len(rows)}
        for key in ("delta_pose", "native_utility", "wrong_utility", "null_utility", "target_identity_drop"):
            comp[key] = sum(r[key] for r in rows) / len(rows)
        comp["no_cross_edge_exact_zero"] = all(r["no_cross_edge_exact_zero"] for r in rows)
        components.append(comp)
    if len(components) != 6:
        raise ValueError(f"frozen development set must contain six components, got {len(components)}")
    return components


def seed_component_mean(result: dict) -> float:
    by_family = defaultdict(list)
    for row in result["development"]:
        by_family[row["family_id"]].append(row["delta_pose"])
    if len(by_family) != 6:
        raise ValueError("seed result must contain six development components")
    means = [sum(values) / len(values) for values in by_family.values()]
    return sum(means) / len(means)


def bootstrap_interval(values: list[float], draws: int = 20000, seed: int = 20261005):
    x = torch.tensor(values, dtype=torch.float64)
    g = torch.Generator().manual_seed(seed)
    indices = torch.randint(len(values), (draws, len(values)), generator=g)
    means = x[indices].mean(dim=1)
    lo, hi = torch.quantile(means, torch.tensor([0.025, 0.975], dtype=torch.float64)).tolist()
    return [float(lo), float(hi)]


def analyze(results: dict[tuple[str, int], dict]) -> dict:
    for arm in ARMS:
        for seed in SEEDS:
            payload = results[(arm, seed)]
            if len(payload.get("development", [])) != 7:
                raise ValueError("each frozen arm/seed must contain exactly seven development records")
            if payload["arm"] != arm or payload["seed"] != seed:
                raise ValueError("result arm/seed provenance mismatch")
            scope = payload.get("scope", {})
            if scope.get("original_pr5_validation_used") or scope.get("original_final_holdout_used"):
                raise ValueError("reserved PR #5 data was used")
            if scope.get("development_evaluations") != 1:
                raise ValueError("development must be evaluated exactly once per arm/seed")

    components = {arm: component_rows(results, arm) for arm in ARMS}
    cf = components["counterfactual"]
    no_cf = components["no_cf"]
    cf_by = {r["family_id"]: r for r in cf}
    no_by = {r["family_id"]: r for r in no_cf}
    if set(cf_by) != set(no_by):
        raise ValueError("arm component identities differ")

    cf_delta = [r["delta_pose"] for r in cf]
    no_delta = [no_by[r["family_id"]]["delta_pose"] for r in cf]
    mean_cf = sum(cf_delta) / len(cf_delta)
    mean_no = sum(no_delta) / len(no_delta)
    interval = bootstrap_interval(cf_delta)
    positive = sum(x > 0 for x in cf_delta)
    target_native = sum(r["native_utility"] for r in cf) / len(cf)
    target_null = sum(r["null_utility"] for r in cf) / len(cf)
    per_seed = {str(seed): seed_component_mean(results[("counterfactual", seed)]) for seed in SEEDS}
    null_contract = all(r["no_cross_edge_exact_zero"] for rows in components.values() for r in rows)

    gates = {
        "positive_components_5_of_6": positive >= 5,
        "mean_delta_pose_positive": mean_cf > 0,
        "bootstrap_lower_positive": interval[0] > 0,
        "counterfactual_exceeds_no_cf": mean_cf > mean_no,
        "native_target_exceeds_permuted_target": target_native > target_null,
        "all_counterfactual_seed_means_positive": all(v > 0 for v in per_seed.values()),
        "no_cross_edge_exact_zero": null_contract,
        "binder_only_invariant_by_frozen_cache_construction": True,
    }
    passed = all(gates.values())
    return {
        "schema_version": 1,
        "decision_status": "PASS_TO_DIFFERENT_DECOY_SOURCE_CONFIRMATION" if passed else "STOP_MECHANISM_SCALE_UP",
        "all_gates_met": passed,
        "n_development_components": 6,
        "positive_component_count": positive,
        "counterfactual_mean_delta_pose": mean_cf,
        "no_cf_mean_delta_pose": mean_no,
        "counterfactual_minus_no_cf": mean_cf - mean_no,
        "counterfactual_bootstrap_95_interval": interval,
        "counterfactual_mean_native_utility": target_native,
        "counterfactual_mean_null_utility": target_null,
        "target_identity_native_minus_null": target_native - target_null,
        "counterfactual_seed_component_means": per_seed,
        "gates": gates,
        "components": components,
        "scope": {
            "novelty_claim": False,
            "binding_success_claim": False,
            "independent_confirmation": False,
            "original_pr5_validation_used": False,
            "original_final_holdout_used": False,
        },
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--analysis-config", type=Path, required=True)
    ap.add_argument("--results-root", type=Path, required=True)
    ap.add_argument("--output-dir", type=Path, required=True)
    args = ap.parse_args()
    config = json.loads(args.analysis_config.read_text(encoding="utf-8"))
    if config.get("status") != "FROZEN_BEFORE_FIRST_SUCCESSOR_DEVELOPMENT_SCORE":
        raise ValueError("analysis configuration is not frozen")
    expected_cache = config["cache_sha256"]
    results = {}
    for arm in ARMS:
        for seed in SEEDS:
            path = args.results_root / f"{arm}_seed{seed}" / "result.json"
            payload = json.loads(path.read_text(encoding="utf-8"))
            if payload.get("cache_sha256") != expected_cache:
                raise ValueError("result cache provenance differs from analysis freeze")
            results[(arm, seed)] = payload
    summary = analyze(results)
    summary["analysis_config_sha256"] = sha256_file(args.analysis_config)
    args.output_dir.mkdir(parents=True, exist_ok=False)
    (args.output_dir / "summary.json").write_text(canonical_json(summary) + "\n", encoding="utf-8")
    gate_lines = "\n".join(f"- {name}: **{value}**" for name, value in summary["gates"].items())
    md = f"""# Successor mechanism pilot — GO/NO-GO\n\nStatus: **{summary['decision_status']}**\n\nThis is a bounded mechanism-development result, not a novelty, affinity, docking-success, or experimental-binding claim.\n\n- counterfactual mean Delta_pose: `{summary['counterfactual_mean_delta_pose']:.6f}`\n- beta=0 mean Delta_pose: `{summary['no_cf_mean_delta_pose']:.6f}`\n- counterfactual minus beta=0: `{summary['counterfactual_minus_no_cf']:.6f}`\n- component bootstrap 95% interval: `[{summary['counterfactual_bootstrap_95_interval'][0]:.6f}, {summary['counterfactual_bootstrap_95_interval'][1]:.6f}]`\n- positive components: `{summary['positive_component_count']}/6`\n- native-minus-permuted target utility: `{summary['target_identity_native_minus_null']:.6f}`\n- per-seed counterfactual component means: `{summary['counterfactual_seed_component_means']}`\n\n## Frozen gates\n\n{gate_lines}\n\nIf any gate is false, the predeclared rule is to preserve the negative result and stop scale-up. If all gates are true, the next step is only an independently frozen confirmation using a different decoy/pose source. The original PR #5 validation and final holdout remain untouched.\n"""
    (args.output_dir / "GO_NO_GO.md").write_text(md, encoding="utf-8")
    print(canonical_json({
        "decision_status": summary["decision_status"],
        "all_gates_met": summary["all_gates_met"],
        "summary_sha256": sha256_file(args.output_dir / "summary.json"),
    }))


if __name__ == "__main__":
    main()
