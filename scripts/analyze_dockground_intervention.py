"""Deterministic pilot analysis for the Dockground matched-pose baseline.

The gate is deliberately asymmetric: a clearly positive effect in an established
baseline is a collision warning.  Failure to meet that bar does not prove absence
of the capability and does not establish novelty of the successor.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np


BOOTSTRAP_SEED = 20261004
BOOTSTRAP_DRAWS = 20000
EXPECTED_COMPLEXES = 8
POSITIVE_FRACTION_GATE = 0.75


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def analyze(values: np.ndarray) -> dict:
    values = np.asarray(values, dtype=float)
    if values.ndim != 1 or len(values) == 0 or not np.isfinite(values).all():
        raise ValueError("finite one-dimensional complex-level deltas required")
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    sampled = values[rng.integers(0, len(values), size=(BOOTSTRAP_DRAWS, len(values)))]
    boot = sampled.mean(axis=1)
    low, high = np.quantile(boot, [0.025, 0.975])
    positive_fraction = float((values > 0).mean())
    collision = bool(low > 0 and positive_fraction >= POSITIVE_FRACTION_GATE)
    return {
        "n_complexes": int(len(values)),
        "mean_delta_pose": float(values.mean()),
        "median_delta_pose": float(np.median(values)),
        "positive_complex_fraction": positive_fraction,
        "bootstrap_seed": BOOTSTRAP_SEED,
        "bootstrap_draws": BOOTSTRAP_DRAWS,
        "bootstrap_95_interval": [float(low), float(high)],
        "baseline_collision_gate": {
            "criterion": (
                "bootstrap 95% lower bound > 0 and at least 75% of complex-level "
                "mean Delta_pose values > 0"
            ),
            "met": collision,
        },
    }


def render_decision(summary: dict, source_sha: str, model_label: str = "CA-ProteinMPNN") -> str:
    lo, hi = summary["bootstrap_95_interval"]
    complete = summary["n_complexes"] == EXPECTED_COMPLEXES
    collision = summary["baseline_collision_gate"]["met"]
    if not complete:
        decision = "INCOMPLETE_PILOT"
    elif collision:
        decision = "BASELINE_COLLISION_SIGNAL"
    else:
        decision = "NO_BASELINE_COLLISION_ESTABLISHED_IN_PILOT"
    return f"""# Dockground {model_label} intervention pilot — GO/NO-GO\n\nStatus: **{decision}**\n\nThis decision concerns one established inverse-folding baseline under the frozen matched-pose endpoint. It is **not a novelty decision** and is not evidence of affinity or experimental binder success.\n\n- Complexes scored: {summary['n_complexes']} (predeclared target {EXPECTED_COMPLEXES})\n- Across-complex mean `Delta_pose`: {summary['mean_delta_pose']:.6f}\n- Median `Delta_pose`: {summary['median_delta_pose']:.6f}\n- Positive-complex fraction: {summary['positive_complex_fraction']:.3f}\n- Deterministic complex-bootstrap 95% interval: [{lo:.6f}, {hi:.6f}]\n- Collision gate: {summary['baseline_collision_gate']['criterion']}\n- Collision gate met: **{str(collision).lower()}**\n- Input analysis CSV SHA256: `{source_sha}`\n\n## Interpretation rule\n\nA positive lower confidence bound together with >=75% positive complexes is treated as a **baseline collision signal**: {model_label} already expresses the controlled correct-pose contribution strongly enough that the successor claim must be weakened or reformulated before training.\n\nIf that gate is not met, the result means only that this pilot did **not establish** the effect in {model_label}. It does not prove the effect is absent in ProteinMPNN, other inverse-folding systems, LOGICA/RedNet-like methods, or larger cohorts. The exact-mechanism literature audit and other matched baselines remain required.\n\nThe original reserved final holdout remains outside this pilot and must not be scored for architecture selection.\n"""


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("analysis_csv", type=Path)
    parser.add_argument("out_dir", type=Path)
    parser.add_argument("--model-label", default="CA-ProteinMPNN")
    args = parser.parse_args()
    with args.analysis_csv.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    values = np.array([float(row["mean_delta_pose"]) for row in rows], dtype=float)
    summary = analyze(values)
    source_sha = sha256_file(args.analysis_csv)
    summary["analysis_csv_sha256"] = source_sha
    summary["model_label"] = args.model_label
    summary["decision_status"] = (
        "INCOMPLETE_PILOT" if len(values) != EXPECTED_COMPLEXES
        else "BASELINE_COLLISION_SIGNAL" if summary["baseline_collision_gate"]["met"]
        else "NO_BASELINE_COLLISION_ESTABLISHED_IN_PILOT"
    )
    args.out_dir.mkdir(parents=True, exist_ok=True)
    (args.out_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    (args.out_dir / "GO_NO_GO.md").write_text(
        render_decision(summary, source_sha, args.model_label), encoding="utf-8")
    print(json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
