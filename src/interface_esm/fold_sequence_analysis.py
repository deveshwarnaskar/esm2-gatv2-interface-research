"""Compare the registered adaptive fold-plus-sequence runs with frozen controls."""
import argparse
import json
import math
from pathlib import Path

from .data.dataset import canonical_json
from .evaluation.metrics import paired_difference, summarize_seeds
from .fold_sequence_successor import ARM, WIDTH
from .successor import ARM_SETTINGS, EXPECTED_INNER, SEEDS
from .successor_analysis import averaged_rows


REFERENCES = ("joint", "intra_wide", "sequence_wide", "intra")


def analyze(runs_root, reference_root):
    reports = {}
    reference = None
    max_baseline_nll_drift = 0.0
    for arm in (ARM,) + REFERENCES:
        reports[arm] = []
        for seed in SEEDS:
            root = Path(runs_root) if arm == ARM else Path(reference_root)
            path = root / arm / f"seed_{seed}" / "result.json"
            r = json.loads(path.read_text())
            c = r["config"]
            if arm == ARM:
                mode, width, attention = "fold_sequence", WIDTH, "gatv2"
                expected_parameters = 229575
            else:
                mode, width, attention = ARM_SETTINGS[arm]
                expected_parameters = None
            if (r["manifest_sha"] != EXPECTED_INNER or r["test_evaluated"] or
                    c["factorized_mode"] != mode or c["hidden_dim"] != width or
                    c["factorized_attention"] != attention or c["seed"] != seed or
                    c["epochs"] != 5 or c["mask_seed"] != 49317 or
                    c["after_layer"] != 3 or c["connectivity"] != "8" or
                    c["geometry"] != "ca" or c["learning_rate"] != 0.001 or
                    c["batch_size"] != 4 or c["wrong_pose_v3"] or
                    (expected_parameters is not None and r["parameters"] != expected_parameters)):
                raise ValueError(f"Invalid result provenance: {path}")
            rows = r["base_validation"]["rows"]
            if reference is None:
                reference = rows
            elif len(rows) != len(reference):
                raise ValueError("Baseline example count mismatch")
            else:
                for a, b in zip(reference, rows):
                    if any(a[k] != b[k] for k in
                           ("example_id", "family", "positions", "n_masked")):
                        raise ValueError("Baseline examples/families/masks differ")
                    drift = abs(a["nll"] - b["nll"])
                    max_baseline_nll_drift = max(max_baseline_nll_drift, drift)
                    if not math.isfinite(drift) or drift > 1e-5:
                        raise ValueError("Excess baseline numerical drift")
            if len(rows) != 64 or len({row["family"] for row in rows}) != 35:
                raise ValueError("Unexpected development population")
            reports[arm].append(r)
    summary = summarize_seeds([r["validation"] for r in reports[ARM]],
                              reports[ARM][0]["base_validation"]["rows"])
    averaged = {arm: averaged_rows(rs) for arm, rs in reports.items()}
    comparisons = {f"{ARM}_minus_{right}": paired_difference(averaged[ARM], averaged[right])
                   for right in REFERENCES}
    return dict(study="adaptive exploratory fold-plus-sequence ablation",
                inner_manifest_sha=EXPECTED_INNER,
                original_validation_or_final_test_evaluated=False,
                matched_wrong_pose_completed=False,
                parameters=reports[ARM][0]["parameters"], seeds=list(SEEDS),
                seed_development_nll=[r["validation"]["family_macro"]["nll"]
                                      for r in reports[ARM]],
                seed_deltas=[r["paired_validation"]["delta_nll"]
                             for r in reports[ARM]],
                seed_ci95=[r["paired_validation"]["ci95"] for r in reports[ARM]],
                family_macro=summary["metrics"]["family_macro"],
                paired_vs_esm=summary["paired_vs_base"],
                seed_nll_std=summary["seed_nll_std"],
                worst_family_harm=max(summary["paired_vs_base"]["per_family"].values()),
                paired_arm_comparisons=comparisons,
                max_baseline_example_nll_drift=max_baseline_nll_drift,
                interpretation="Adaptive exploratory comparison on reused development families; no independent confirmation, physical pose utility, binding efficacy or novelty claim")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--runs", required=True)
    p.add_argument("--reference-root", required=True)
    p.add_argument("--output", required=True)
    a = p.parse_args()
    report = analyze(a.runs, a.reference_root)
    with Path(a.output).open("x") as out:
        out.write(canonical_json(report)+"\n")
    print(canonical_json(dict(nll=report["family_macro"]["nll"],
                              paired_vs_esm=report["paired_vs_esm"],
                              comparisons={k: dict(delta_nll=v["delta_nll"], ci95=v["ci95"])
                                           for k, v in report["paired_arm_comparisons"].items()})))


if __name__ == "__main__":
    main()
