"""Aggregate all exploratory successor seeds and compare paired families.

Run only after all eight arms and all three seeds exist. This script cannot read
original validation/test manifests and refuses partial/mismatched result sets.
"""
import argparse
import json
import math
from pathlib import Path
from .data.dataset import canonical_json
from .evaluation.metrics import aggregate, paired_difference, summarize_seeds
from .successor import ARMS, SEEDS, EXPECTED_INNER, ARM_SETTINGS


def averaged_rows(reports):
    maps = [{r["example_id"]: r for r in report["validation"]["rows"]}
            for report in reports]
    base = reports[0]["base_validation"]["rows"]
    rows = []
    for ref in base:
        ident = ref["example_id"]
        row = dict(maps[0][ident])
        for k in ("nll", "top1", "top5"):
            row[k] = sum(m[ident][k] for m in maps)/len(maps)
        row["perplexity"] = math.exp(row["nll"])
        row.pop("true_log_probs", None)
        rows.append(row)
    return rows


def analyze(root):
    root = Path(root)
    runs = {}
    baseline = None
    max_baseline_nll_drift = 0.0
    for arm in ARMS:
        reports = []
        for seed in SEEDS:
            path = root / arm / f"seed_{seed}" / "result.json"
            report = json.loads(path.read_text())
            cfg = report["config"]
            mode, width, attention = ARM_SETTINGS[arm]
            if (cfg["factorized_mode"] != mode or cfg["factorized_attention"] != attention or
                    cfg["hidden_dim"] != width or cfg["seed"] != seed or
                    cfg["epochs"] != 5 or cfg["wrong_pose_v3"] or
                    report["manifest_sha"] != EXPECTED_INNER or report["test_evaluated"]):
                raise ValueError(f"Invalid result provenance: {path}")
            rows = report["base_validation"]["rows"]
            if baseline is None:
                baseline = rows
            else:
                if len(rows) != len(baseline):
                    raise ValueError("Baseline example count differs")
                for a, b in zip(baseline, rows):
                    if (a["example_id"] != b["example_id"] or
                            a["family"] != b["family"] or
                            a["positions"] != b["positions"] or
                            a["n_masked"] != b["n_masked"]):
                        raise ValueError("Baseline IDs/families/masks differ")
                    drift = abs(a["nll"] - b["nll"])
                    max_baseline_nll_drift = max(max_baseline_nll_drift, drift)
                    if drift > 1e-5:
                        raise ValueError("Baseline numerical drift exceeds 1e-5")
            reports.append(report)
        runs[arm] = reports
    summary, averaged = {}, {}
    for arm, reports in runs.items():
        values = summarize_seeds([r["validation"] for r in reports],
                                 reports[0]["base_validation"]["rows"])
        averaged[arm] = averaged_rows(reports)
        deltas = [r["paired_validation"] for r in reports]
        family = values["paired_vs_base"]["per_family"]
        summary[arm] = dict(parameters=reports[0]["parameters"],
                            seeds=list(SEEDS),
                            seed_development_nll=[r["validation"]["family_macro"]["nll"] for r in reports],
                            seed_deltas=[d["delta_nll"] for d in deltas],
                            seed_ci95=[d["ci95"] for d in deltas],
                            family_macro=values["metrics"]["family_macro"],
                            paired_vs_esm=values["paired_vs_base"],
                            seed_nll_std=values["seed_nll_std"],
                            worst_family_harm=max(family.values()),
                            n_families=len(family))
    comparisons = {}
    for left, right in (("pose", "sequence"), ("pose", "intra"),
                        ("joint", "sequence_wide"), ("joint", "pose_wide"),
                        ("joint", "intra_wide"), ("pose", "pose_mean")):
        comparisons[f"{left}_minus_{right}"] = paired_difference(
            averaged[left], averaged[right])
    return dict(study="partial factorized successor; no matched wrong-pose arm",
                inner_manifest_sha=EXPECTED_INNER,
                original_validation_or_final_test_evaluated=False,
                matched_wrong_pose_completed=False,
                arms=summary, paired_arm_comparisons=comparisons,
                max_baseline_example_nll_drift=max_baseline_nll_drift,
                interpretation="Exploratory family bootstrap after averaging three seeds; no physical pose utility or architectural novelty claim")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--runs", required=True)
    p.add_argument("--output", required=True)
    a = p.parse_args()
    report = analyze(a.runs)
    path = Path(a.output)
    with path.open("x") as out:
        out.write(canonical_json(report)+"\n")
    print(canonical_json({k: {"delta": v["paired_vs_esm"]["delta_nll"],
                              "ci95": v["paired_vs_esm"]["ci95"]}
                          for k, v in report["arms"].items()}))


if __name__ == "__main__":
    main()
