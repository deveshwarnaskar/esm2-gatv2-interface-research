"""Frozen descriptive AB-Bind paired-target outcome analysis."""

from __future__ import annotations

import argparse
import csv
import io
import json
import math
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

from ab_bind_paired_structure_gate import MUT, fetch


def rho(x: list[float], y: list[float]):
    if len(x) < 3 or len(set(x)) < 2 or len(set(y)) < 2:
        return None
    value = float(spearmanr(x, y).statistic)
    return value if math.isfinite(value) else None


def compare(rows: list[dict], seed: int) -> dict:
    rng = np.random.default_rng(seed)
    outcome = [r["observed_favorable_contrast"] for r in rows]
    output = {"n": len(rows)}
    by_site = defaultdict(list)
    for r in rows:
        m = MUT.fullmatch(r["mutation"])
        by_site[(m[1], m[3], m[4])].append(r)
    sites = sorted(by_site)
    output["n_mutation_sites"] = len(sites)
    for name in ("complex_contrast", "interface_correction_contrast", "binder_only_contrast"):
        values = [r[name] for r in rows]
        output[name] = {"spearman": rho(outcome, values)}
        concordant = [math.copysign(1, a) == math.copysign(1, b)
                      for a, b in zip(outcome, values) if a != 0 and b != 0]
        output[name]["sign_agreement"] = sum(concordant) / len(concordant) if concordant else None
        output[name]["n_nonzero_sign_pairs"] = len(concordant)
        sims = []
        for _ in range(2000):
            sampled = [r for idx in rng.integers(len(sites), size=len(sites))
                       for r in by_site[sites[idx]]]
            value = rho([r["observed_favorable_contrast"] for r in sampled],
                        [r[name] for r in sampled])
            if value is not None:
                sims.append(value)
        output[name]["site_bootstrap_defined"] = len(sims)
        output[name]["site_bootstrap_undefined"] = 2000 - len(sims)
        output[name]["site_bootstrap_ci95"] = [float(x) for x in np.quantile(sims, [.025, .975])] if sims else None
    for target_index, suffix in ((0, "a"), (1, "b")):
        eligible = [(r, r["ddG_kcal_mol"][target_index]) for r in rows]
        output["per_target_" + suffix] = {
            name: rho([-v for _, v in eligible], [r[name][target_index] for r, _ in eligible])
            for name in ("binder_only_log_odds", "complex_log_odds")
        }
    return output


def analyze(predictions: dict) -> dict:
    if predictions["protocol"] != "AB_BIND_OFFICIAL_MPNN_DIFFERENTIAL_FREEZE_20261007" or predictions["n_mutation_pairs"] != 51:
        raise ValueError("not the frozen blinded 51-pair prediction artifact")
    raw, digest = fetch("AB-Bind_experimental_data.csv", 1_000_000)
    if digest != "078ab9b5c64459d5aa2e39cfdfbabdedcd946fa6bccfb49d81f59df2e175e29f":
        raise ValueError("source CSV changed after geometry audit")
    source = defaultdict(list)
    for item in csv.DictReader(io.StringIO(raw.decode("latin-1"))):
        key = (item["#PDB"], item["Mutation"])
        source[key].append(item)
    rows = []
    rejected = []
    for row in predictions["rows"]:
        a, b = row["pdbs"]
        key = row["mutation"]
        candidates = [source[(pdb, key)] for pdb in (a, b)]
        if any(len(x) != 1 for x in candidates):
            rejected.append({"pdbs": [a, b], "mutation": key,
                             "reason": "MISSING_OR_DUPLICATE_SOURCE_ROW",
                             "source_row_counts": [len(x) for x in candidates]})
            continue
        pair = [x[0] for x in candidates]
        assay_fields = ("Assay Name", "Assay pH", "Assay Temp (Celcius)")
        if any(pair[0][k] != pair[1][k] for k in assay_fields):
            rejected.append({"pdbs": [a, b], "mutation": key, "reason": "ASSAY_METADATA_MISMATCH"})
            continue
        try:
            ddg = [float(x["ddG(kcal/mol)"]) for x in pair]
        except ValueError:
            ddg = None
        if ddg is None or not all(math.isfinite(v) for v in ddg):
            rejected.append({"pdbs": [a, b], "mutation": key, "reason": "NONFINITE_OR_CENSORED_VALUE",
                             "raw_ddG": [x["ddG(kcal/mol)"] for x in pair]})
            continue
        binder = [row["scoring"][p]["binder"]["log_odds_mut_wt"] for p in (a, b)]
        complex_ = [row["scoring"][p]["complex"]["log_odds_mut_wt"] for p in (a, b)]
        data = {"pdbs": [a, b], "mutation": key,
                "assay_name": pair[0]["Assay Name"], "assay_pH": pair[0]["Assay pH"],
                "assay_temperature_C": pair[0]["Assay Temp (Celcius)"],
                "ddG_kcal_mol": ddg, "observed_favorable_contrast": ddg[1] - ddg[0],
                "binder_only_log_odds": binder, "complex_log_odds": complex_,
                "binder_only_contrast": binder[0] - binder[1],
                "complex_contrast": complex_[0] - complex_[1],
                "interface_correction_contrast": (complex_[0] - binder[0]) - (complex_[1] - binder[1]),
                "potential_8kcal_censor": any(abs(v) >= 7.9 for v in ddg)}
        rows.append(data)
    panels = {}
    for name in (("3BDY", "3BE1"), ("2NYY", "HM_2NYY"), ("3BN9", "HM_3BN9")):
        selected = [r for r in rows if tuple(r["pdbs"]) == name]
        sensitivity = [r for r in selected if not r["potential_8kcal_censor"]]
        panels["/".join(name)] = {
            "all_finite": compare(selected, 49317),
            "exclude_abs_ddG_ge_7p9": compare(sensitivity, 49317),
            "n_censor_sensitivity_excluded": len(selected) - len(sensitivity),
        }
    return {"protocol": "AB_BIND_DIFFERENTIAL_ANALYSIS_FREEZE_20261007",
            "source_csv_sha256": digest, "prediction_sha256": None,
            "n_prediction_pairs": 51, "n_finite_assay_pairs": len(rows),
            "rejected": rejected, "panels": panels, "rows": rows,
            "interpretation": "Descriptive three-system matched mutation diagnostic; no family-generalization or binding-design novelty claim."}


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--predictions", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    import hashlib
    raw = args.predictions.read_bytes()
    result = analyze(json.loads(raw))
    result["prediction_sha256"] = hashlib.sha256(raw).hexdigest()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
