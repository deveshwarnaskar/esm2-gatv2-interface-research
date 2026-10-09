"""Audit saved aggregate metrics and anonymous metric counterexamples.

No model execution, sequence generation, new predictions or dataset acquisition.
The input is the already published, pinned V12 smoke result, not a new evaluation.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path


EXPECTED_BLOB = "e1bdf0868e2cd4ca82ee8090300052f8b52f89b3"
EXPECTED_SHA256 = "c7a102e47d10eae12263589a176dc6d81ce01f0a324baab2707db7782a5d6de1"
SOURCE_COMMIT = "3530b3bc7e813a160fba223321f9a0b662b0aa22"


def categorical_metrics(probabilities, true_class=0):
    if not math.isclose(sum(probabilities), 1.0, abs_tol=1e-12):
        raise ValueError("probabilities must sum to one")
    if not all(0.0 < p <= 1.0 for p in probabilities):
        raise ValueError("invalid probabilities")
    predicted = max(range(len(probabilities)), key=probabilities.__getitem__)
    return {"probabilities": probabilities, "true_class": true_class,
            "nll_nats": -math.log(probabilities[true_class]),
            "predicted_class": predicted, "top1_correct": predicted == true_class}


def audit(raw):
    blob = hashlib.sha1(b"blob " + str(len(raw)).encode() + b"\0" + raw).hexdigest()
    digest = hashlib.sha256(raw).hexdigest()
    if blob != EXPECTED_BLOB or digest != EXPECTED_SHA256:
        raise ValueError("input does not match the pinned published smoke result")
    source = json.loads(raw)
    if source["original_validation_or_final_holdout_scored"] is not False:
        raise ValueError("unexpected saved protected-data flag")
    if source["independent_validation"] is not False:
        raise ValueError("unexpected evaluation scope")
    if (source["config"]["epochs"], source["config"]["seed"]) != (1, 7):
        raise ValueError("unexpected smoke configuration")

    entries = {"base": source["base_validation"]}
    for arm in ("standard", "v12"):
        entries[arm + "_actual"] = source["arms"][arm]["actual"]
        entries[arm + "_rolled"] = source["arms"][arm]["rolled_registration"]
    metrics = {}
    for name, entry in entries.items():
        families = list(entry["per_family"].values())
        if len(families) != 43:
            raise ValueError("unexpected family count")
        saved = entry["family_macro"]
        for key in ("nll", "top1", "top5"):
            reconstructed = math.fsum(f[key] for f in families) / len(families)
            if not math.isclose(reconstructed, saved[key], rel_tol=0.0, abs_tol=1e-12):
                raise ValueError(f"macro arithmetic mismatch: {name}/{key}")
        if not math.isclose(math.exp(saved["nll"]), saved["perplexity"], rel_tol=1e-12):
            raise ValueError("unexpected perplexity convention")
        metrics[name] = {key: saved[key] for key in ("nll", "perplexity", "top1", "top5")}

    base_delta = metrics["v12_actual"]["nll"] - metrics["base"]["nll"]
    standard_delta = metrics["v12_actual"]["nll"] - metrics["standard_actual"]["nll"]
    utilities = {arm: metrics[arm + "_rolled"]["nll"] - metrics[arm + "_actual"]["nll"]
                 for arm in ("standard", "v12")}
    utility_gain = utilities["v12"] - utilities["standard"]
    escalate = standard_delta <= 0.02 and utility_gain >= 0.005
    if escalate != source["predeclared_escalation_to_larger_dev_comparison"]:
        raise ValueError("gate mismatch")
    reported_ci = source["arms"]["v12"]["paired_vs_frozen_esm"]["ci95"]

    same_a = categorical_metrics([0.4, 0.3, 0.2, 0.1])
    same_b = categorical_metrics([0.4, 0.5, 0.05, 0.05])
    better_a = categorical_metrics([0.35, 0.34, 0.2, 0.11])
    better_b = categorical_metrics([0.4, 0.5, 0.05, 0.05])
    if same_a["nll_nats"] != same_b["nll_nats"] or same_a["top1_correct"] == same_b["top1_correct"]:
        raise ValueError("equal-loss counterexample failed")
    if not (better_b["nll_nats"] < better_a["nll_nats"] and
            better_a["top1_correct"] and not better_b["top1_correct"]):
        raise ValueError("better-loss counterexample failed")

    return {
        "schema_version": 1, "status": "saved_usefulness_claims_audited",
        "source": {"commit": SOURCE_COMMIT,
                   "path": "results/v12_nested_smoke_20261008_3196a8ba/result.json",
                   "git_blob_sha": blob, "sha256": digest},
        "scope": "aggregate arithmetic and anonymous categorical counterexamples only",
        "family_macro_metrics": metrics,
        "nll_units": "natural-log loss; equal weight per family",
        "v12_minus_base_nll": base_delta,
        "v12_minus_standard_nll": standard_delta,
        "perplexity_ratio_v12_to_base": math.exp(base_delta),
        "relative_perplexity_reduction_percent": -100.0 * math.expm1(base_delta),
        "relative_perplexity_interpretation": "a reconstruction metric, not a protein-quality percentage",
        "top1_change_percentage_points_vs_base": 100.0 * (metrics["v12_actual"]["top1"] - metrics["base"]["top1"]),
        "top5_change_percentage_points_vs_base": 100.0 * (metrics["v12_actual"]["top5"] - metrics["base"]["top5"]),
        "reported_base_delta_ci95": reported_ci,
        "reported_ci_contains_zero": reported_ci[0] <= 0.0 <= reported_ci[1],
        "ci_reproduced": False,
        "registration_utility_gain": utility_gain,
        "minimum_registration_utility_gain": 0.005,
        "fraction_of_required_utility_gain": utility_gain / 0.005,
        "escalate": escalate,
        "anonymous_counterexamples": {"same_nll_different_top1": [same_a, same_b],
                                      "better_nll_worse_top1": [better_a, better_b]},
        "claims": {
            "large_reconstruction_gain": "unsupported; small point estimate and reported interval includes zero",
            "improved_top1_or_top5": "absent in the saved family-macro results",
            "improved_fold_or_physical_properties": "not evaluated by this smoke",
            "docking_pose_generation": "not an output of the inspected InterfaceESM.forward contract",
            "perfect_de_novo_design_or_docking": "unsupported",
            "historical_originality": "separate question; this script cannot establish priority"
        },
        "new_fit": False, "new_predictions": False, "holdout_access": False,
        "split_membership_certified": False
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    result = audit(Path(args.input).read_bytes())
    Path(args.output).write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({key: result[key] for key in
                      ("status", "v12_minus_base_nll", "relative_perplexity_reduction_percent",
                       "top1_change_percentage_points_vs_base", "top5_change_percentage_points_vs_base", "escalate")}))


if __name__ == "__main__":
    main()
