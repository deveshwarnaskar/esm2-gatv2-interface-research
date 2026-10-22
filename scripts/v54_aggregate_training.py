"""Summarize six V54 pilot trainings without touching train/test/holdout labels.

Inputs are fixed published-in-repo experiment reports, not a source of selection.
"""
from __future__ import annotations
import argparse, json, statistics
from pathlib import Path


def main(root: Path, dest: Path):
    rows = []
    manifest = None
    for arch, prefix in [
        ("v52_oriented", "v54_train_v52_geometry"),
        ("gatv2_ca_baseline", "v54_gatv2_ca"),
    ]:
        for seed in (7, 11, 23):
            path = root / "results" / f"{prefix}_seed{seed}.json"
            r = json.loads(path.read_text())
            if (r["seed"] != seed or r["architecture"] != arch
                    or r["train_examples"] != 6 or r["validation_examples"] != 5
                    or r["evidence_residual_gate"] not in (None, 0.0)
                    or r["best_epoch"] not in (1, 2, 3)):
                raise ValueError(f"Invalid V54 experiment report: {path}")
            if manifest is None:
                manifest = r["manifest_sha256"]
            if r["manifest_sha256"] != manifest:
                raise ValueError("Different manifests across comparisons")
            if len(r["rows"]) != 5 or len(set(x["example_id"] for x in r["rows"])) != 5:
                raise ValueError("Invalid 5-example validation group")
            rows.append({
                "arch": arch,
                "seed":seed,
                "best_epoch":r["best_epoch"],
                "validation_nll":r["mean_trained_v52_geometry_validation_nll"],
                "esm2_nll":r["mean_plain_esm2_validation_nll"],
                "delta_vs_esm2":r["delta_vs_esm2"],
                "active_gradient_parameters":r["active_gradient_params_last_train_step"],
                "inactive_gradient_parameters":r["inactive_gradient_params_last_train_step"],
                "checkpoint":r["checkpoint_file"],
            })
    baseline_vals = [r["esm2_nll"] for r in rows]
    if max(baseline_vals)-min(baseline_vals)>1e-7:
        raise ValueError("Different ESM2 baselines across runs")
    groups = {}
    for arch in ("v52_oriented", "gatv2_ca_baseline"):
        subset=[r for r in rows if r["arch"]==arch]
        groups[arch] = {
            "mean_val_nll":statistics.mean(r["validation_nll"] for r in subset),
            "sd_val_nll":statistics.stdev(r["validation_nll"] for r in subset),
            "mean_delta_nll_vs_esm2":statistics.mean(r["delta_vs_esm2"] for r in subset),
            "individual_deltas":[r["delta_vs_esm2"] for r in subset],
            "runs_better_than_esm2":sum(r["delta_vs_esm2"]<0 for r in subset)
        }
    result={
        "status":"TRAINED_PILOT_NEGATIVE_OR_NEAR_NULL",
        "interpretation":"Only software and small pilot masked-residue evaluation. No published design improvement or V49 evidence transfer.",
        "manifest_sha256":manifest,
        "splits":{"training_complexes":6,"validation_complexes":5,"protected_final_holdout_read":False,"pilot_test_read":False},
        "comparison":"Official ESM2 8M frozen baseline vs trained 31-D oriented interface GATv2 branch vs trained 16-D CA-distance interface GATv2",
        "training":{"epochs":3,"seeds":[7,11,23],"validation_selects_best_epoch":True,"v49_response_panels_supplied":False},
        "baseline_mean_esm2_nll":baseline_vals[0],
        "groups":groups,
        "rows":rows,
        "warnings":[
            "V52 without measured response input is an ordinary graph adapter; its novel response-specific path was not trained.",
            "Only 6 train and 5 validation complexes; generalization and publishability cannot be inferred.",
            "Small deltas are near numerical/measurement noise and must not be advertised as useful gains.",
            "Original historical Stage C negative result remains preserved."
        ]
    }
    dest.parent.mkdir(parents=True,exist_ok=True)
    dest.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2))


if __name__ == "__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,default=Path("."))
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    main(a.root.resolve(),a.out)

