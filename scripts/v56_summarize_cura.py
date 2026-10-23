"""Summarize fixed-seed V56 pilot and source-derived development outcomes.

Family bootstrap is descriptive: this is not independent benchmark validation.
"""
import json
import random
from collections import defaultdict
from pathlib import Path


def summarize(root, prefix, seeds=(7, 11, 23)):
    records = {}
    for arch in ("gatv2", "mean"):
        records[arch] = [
            json.loads((root / f"{prefix}_{arch}_seed{s}.json").read_text())
            for s in seeds
        ]
    family_deltas = defaultdict(lambda: defaultdict(list))
    stats = {}
    for arch, runs in records.items():
        mean_keys = ("esm_nll", "cura_nll", "always_on_nll",
                     "counterfactual_nll", "esm_top1", "cura_top1",
                     "always_on_top1", "mean_utility")
        means = {k: sum(r["means"][k] for r in runs) / len(runs) for k in mean_keys}
        n_rows = len(runs[0]["rows"])
        native_wins = sum(
            int(row["cura_nll"] < row["counterfactual_nll"])
            for run in runs for row in run["rows"]
        ) / (len(runs) * n_rows)
        for run in runs:
            for row in run["rows"]:
                fam = row["family"]
                family_deltas[arch][fam].append(row["cura_nll"] - row["esm_nll"])
        stats[arch] = {
            "means": means,
            "delta_cura_vs_esm": means["cura_nll"] - means["esm_nll"],
            "delta_always_on_vs_cura": means["always_on_nll"] - means["cura_nll"],
            "delta_native_vs_cf": means["cura_nll"] - means["counterfactual_nll"],
            "native_wins_fraction": native_wins,
            "n_complexes": n_rows,
            "n_families": len(family_deltas[arch]),
            "per_seed_cura_nll": {str(s): r["means"]["cura_nll"]
                                  for s, r in zip(seeds, runs)},
        }
    # Bootstrap family means paired across the same seeds.
    fams = sorted(family_deltas["gatv2"])
    if fams != sorted(family_deltas["mean"]):
        raise ValueError("Mismatched family splits")
    family_values = {}
    for fam in fams:
        g = family_deltas["gatv2"][fam]
        m = family_deltas["mean"][fam]
        family_values[fam] = {
            "gatv2_delta": sum(g) / len(g),
            "mean_delta": sum(m) / len(m),
        }
    rng = random.Random(20261023)
    draws = {"gatv2_delta": [], "mean_delta": [], "gatv2_minus_mean": []}
    for _ in range(3000):
        picked = [fams[rng.randrange(len(fams))] for _ in fams]
        ga = sum(family_values[f]["gatv2_delta"] for f in picked) / len(picked)
        me = sum(family_values[f]["mean_delta"] for f in picked) / len(picked)
        draws["gatv2_delta"].append(ga)
        draws["mean_delta"].append(me)
        draws["gatv2_minus_mean"].append(ga - me)
    ci = {}
    for key, vals in draws.items():
        vals.sort()
        ci[key] = [vals[int(0.025 * len(vals))], vals[int(0.975 * len(vals))]]
    return {
        "status": "COMPLETED_TRAINED_DEVELOPMENT_COMPARISON_NO_PUBLISHABLE_CLAIM",
        "split": prefix, "seeds": list(seeds), "epoch_selection": "fixed_final_epoch_3",
        "stats": stats, "paired_family_bootstrap_95ci": ci,
        "note": "These are historical train-derived development complexes, not independent validation. "
                "Counterfactual is a shifted target registration with fixed geometry features, "
                "not a physically valid perturbed pose.",
    }


if __name__ == "__main__":
    root = Path("results")
    pilot = summarize(root, "v56") if all(
        (root / f"v56_{a}_seed{s}.json").exists()
        for a in ("gatv2", "mean") for s in (7, 11, 23)) else None
    # Pilot seed7 initially used 'cura' filename before final naming.
    if pilot is None:
        pilot_src = root / "v56_cura_seed7.json"
        pilot_dest = root / "v56_gatv2_seed7.json"
        if pilot_src.exists() and not pilot_dest.exists():
            pilot_dest.write_text(pilot_src.read_text())
        pilot = summarize(root, "v56")
    large = summarize(root, "v56_large")
    output = {"pilot": pilot, "qualified_source": large}
    (root / "v56_summary.json").write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")
    for name, summary in output.items():
        print(json.dumps({"split": name,
                          "gatv2": summary["stats"]["gatv2"],
                          "mean": summary["stats"]["mean"],
                          "family_ci": summary["paired_family_bootstrap_95ci"]}), flush=True)
