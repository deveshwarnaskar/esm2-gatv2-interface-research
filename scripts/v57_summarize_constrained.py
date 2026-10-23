"""Matched paired V57 experiment summary. Descriptive family-cluster bootstrap only."""
from __future__ import annotations
import argparse
import json
import random
from collections import defaultdict
from pathlib import Path


def mean(xs):
    return sum(xs) / len(xs)


def bootstrap_ci(rows, key, *, repetitions=5000, seed=2026):
    groups = defaultdict(list)
    for r in rows:
        groups[r["family"]].append(r)
    families = sorted(groups)
    rng = random.Random(seed)
    values = []
    for _ in range(repetitions):
        chosen = [groups[families[rng.randrange(len(families))]]
                  for _ in range(len(families))]
        values.append(mean([row[key] for group in chosen for row in group]))
    values.sort()
    return [values[int(0.025 * repetitions)], values[int(0.975 * repetitions)]]


def run(args):
    paths = {arm: [args.results / f"v57_{arm}_seed{s}.json"
                   for s in (7, 11, 23)] for arm in ("gatv2", "mean")}
    data = {arm: [json.loads(p.read_text()) for p in p_list]
            for arm, p_list in paths.items()}
    all_runs = sum(data.values(), [])
    hashes = {d["manifest_sha256"] for d in all_runs}
    if len(hashes) != 1:
        raise ValueError("Mismatched provenance across runs")
    if {(d["train_n"], d["dev_n"]) for d in all_runs} != {(222, 62)}:
        raise ValueError("Wrong source development split")
    for arm in data:
        for expected_seed, run in zip((7, 11, 23), data[arm]):
            if run["seed"] != expected_seed or run["attention"] != arm:
                raise ValueError("Run/seed mismatch")
    ids = [r["id"] for r in data["gatv2"][0]["rows"]]
    if len(ids) != len(set(ids)):
        raise ValueError("Repeated development example")
    index = {arm: [{r["id"]: r for r in run["rows"]} for run in runs]
             for arm, runs in data.items()}
    summaries = {}
    by_example = []
    for id_ in ids:
        refs = [index[arm][k][id_] for arm in ("gatv2", "mean") for k in range(3)]
        if len({r["family"] for r in refs}) != 1:
            raise ValueError("Family mismatch in paired comparisons")
        if len({r["esm_nll"] for r in refs}) != 1:
            raise ValueError("ESM baseline mismatch in paired comparisons")
        base = refs[0]["esm_nll"]
        g = mean([index["gatv2"][k][id_]["fused_nll"] for k in range(3)])
        m = mean([index["mean"][k][id_]["fused_nll"] for k in range(3)])
        gt = mean([index["gatv2"][k][id_]["fused_top1"] for k in range(3)])
        mt = mean([index["mean"][k][id_]["fused_top1"] for k in range(3)])
        bt = refs[0]["esm_top1"]
        by_example.append({
            "id": id_, "family": refs[0]["family"],
            "esm_nll": base, "gatv2_nll": g, "mean_nll": m,
            "esm_top1": bt, "gatv2_top1": gt, "mean_top1": mt,
            "gat_minus_esm": g - base, "mean_minus_esm": m - base,
            "gat_minus_mean": g - m,
            "gat_top1_minus_esm": gt - bt,
            "gat_minus_scrambled": g - mean([index["gatv2"][k][id_]["shuffled_target_nll"] for k in range(3)]),
        })
    for arm in ("gatv2", "mean"):
        summaries[arm] = {
            "seed_macro_nll": [round(run["means"]["fused_nll"], 9) for run in data[arm]],
            "seed_macro_top1": [round(run["means"]["fused_top1"], 9) for run in data[arm]],
            "three_seed_macro_nll": mean([run["means"]["fused_nll"] for run in data[arm]]),
            "three_seed_macro_top1": mean([run["means"]["fused_top1"] for run in data[arm]]),
        }
    summaries["frozen_esm2"] = {
        "macro_nll": mean([r["esm_nll"] for r in by_example]),
        "macro_top1": mean([r["esm_top1"] for r in by_example]),
    }
    paired = {}
    for key in ("gat_minus_esm", "mean_minus_esm", "gat_minus_mean",
                "gat_top1_minus_esm", "gat_minus_scrambled"):
        paired[key] = {
            "macro_difference": mean([r[key] for r in by_example]),
            "descriptive_95pct_family_cluster_CI": bootstrap_ci(by_example, key),
        }
    out = {
        "status": "NO_CLAIM_OF_IMPROVEMENT_PENDING_EXTERNAL_VALIDATION",
        "n_train": 222, "n_dev": len(by_example),
        "n_dev_families": len({r["family"] for r in by_example}),
        "manifest_sha256": next(iter(hashes)),
        "seeds": [7, 11, 23], "epochs": 2, "cap_per_vocab_logit": 0.15,
        "architecture": "frozen official ESM-2 8M + trainable bounded GATv2",
        "metric": "masked native sequence recovery, not affinity",
        "test_and_sealed_holdout_untouched": True,
        "results": summaries, "paired": paired,
        "claim_gate": {
            "nll_improvement_over_frozen_esm2_at_least_1pct": paired["gat_minus_esm"]["macro_difference"] <= -0.01 * summaries["frozen_esm2"]["macro_nll"],
            "gatv2_better_than_mean_by_family_ci": paired["gat_minus_mean"]["descriptive_95pct_family_cluster_CI"][1] < 0,
            "no_top1_regression": paired["gat_top1_minus_esm"]["macro_difference"] >= 0,
        },
        "per_complex_paired_rows": by_example,
    }
    out["claim_gate"]["pass"] = all(out["claim_gate"].values())
    args.out.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(json.dumps({k: out[k] for k in ("n_train", "n_dev", "n_dev_families", "results", "paired", "claim_gate")}, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--results", type=Path, default=Path("results"))
    parser.add_argument("--out", type=Path, default=Path("results/v57_summary.json"))
    run(parser.parse_args())

