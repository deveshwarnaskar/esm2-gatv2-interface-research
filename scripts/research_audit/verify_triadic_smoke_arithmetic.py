"""Verify the pinned published triadic smoke aggregates without model execution."""

import argparse
import hashlib
import json
import math
from pathlib import Path


EXPECTED_BLOB = "ef1e1af7c657a6dc105c6693154eab598d4cca7c"
EXPECTED_SHA256 = "82b2635bc8ad91926b9dcc5389b6f33bdcd86fd287f914ab8c8dc1f53a758e9c"
EXPECTED_MANIFEST = "cd6a83b1d2fedac1aedc71efd97e1f938690e2f6528373ed94916b079d39cc13"


def verify(raw):
    blob = hashlib.sha1(b"blob " + str(len(raw)).encode() + b"\0" + raw).hexdigest()
    digest = hashlib.sha256(raw).hexdigest()
    if blob != EXPECTED_BLOB or digest != EXPECTED_SHA256:
        raise ValueError("input differs from the pinned published result")
    source = json.loads(raw)
    if source["original_validation_or_final_holdout_scored"] is not False or source["independent_validation"] is not False:
        raise ValueError("unexpected saved scope flags")
    if (source["config"]["epochs"], source["config"]["seed"]) != (1, 14):
        raise ValueError("unexpected saved smoke configuration")
    if source["manifest_sha256"] != EXPECTED_MANIFEST:
        raise ValueError("unexpected source manifest")
    entries = {"base": source["base_validation"]}
    for arm in ("standard", "v14"):
        entries[arm + "_actual"] = source["arms"][arm]["actual"]
        entries[arm + "_rolled"] = source["arms"][arm]["rolled_registration"]
    metrics, errors = {}, []
    for name, entry in entries.items():
        if (entry["n_examples"], entry["n_families"], entry["n_masked"]) != (58, 49, 153):
            raise ValueError("unexpected saved evaluation counts")
        families = list(entry["per_family"].values())
        if len(families) != 49:
            raise ValueError("unexpected family aggregate count")
        saved = entry["family_macro"]
        for metric in ("nll", "top1", "top5"):
            reconstructed = math.fsum(f[metric] for f in families) / 49
            error = abs(reconstructed - saved[metric])
            if error > 1e-12:
                raise ValueError("saved macro arithmetic mismatch")
            errors.append({"arm": name, "metric": metric, "error": error})
        if not math.isclose(math.exp(saved["nll"]), saved["perplexity"], rel_tol=1e-12):
            raise ValueError("unexpected perplexity convention")
        metrics[name] = saved
    utilities = {arm: metrics[arm + "_rolled"]["nll"] - metrics[arm + "_actual"]["nll"]
                 for arm in ("standard", "v14")}
    for arm, utility in utilities.items():
        if abs(utility - source["arms"][arm]["registration_utility"]) > 1e-12:
            raise ValueError("saved utility mismatch")
    actual_delta = metrics["v14_actual"]["nll"] - metrics["standard_actual"]["nll"]
    utility_delta = utilities["v14"] - utilities["standard"]
    gate = source["decision_metrics"]
    if gate["nll_threshold"] != 0.02 or gate["registration_utility_threshold"] != 0.005:
        raise ValueError("frozen thresholds differ")
    if abs(actual_delta - gate["v14_minus_standard_actual_family_nll"]) > 1e-12:
        raise ValueError("saved actual delta mismatch")
    if abs(utility_delta - gate["v14_minus_standard_registration_utility"]) > 1e-12:
        raise ValueError("saved utility delta mismatch")
    conditions = {"nll_condition_pass": actual_delta <= 0.02,
                  "utility_condition_pass": utility_delta >= 0.005}
    escalate = all(conditions.values())
    if escalate != source["escalate"] or source["decision"] != "DO_NOT_ESCALATE_UNDER_FROZEN_RULE":
        raise ValueError("saved gate decision mismatch")
    base_delta = metrics["v14_actual"]["nll"] - metrics["base"]["nll"]
    reported_ci = source["arms"]["v14"]["paired_vs_frozen_esm"]["ci95"]
    return {
        "schema_version": 1, "status": "triadic_negative_smoke_arithmetic_verified",
        "source_commit": "2c5711d8218efa6dc465d75e5ed3e4cd6f7d4de2",
        "source_path": "results/v14_nested_smoke_20261008_cd6a83b1/result.json",
        "source_git_blob_sha": blob, "source_sha256": digest,
        "manifest_sha256": EXPECTED_MANIFEST, "checks": errors,
        "family_macro_metrics": metrics, "registration_utilities": utilities,
        "v14_minus_standard_actual_nll": actual_delta,
        "v14_minus_standard_registration_utility": utility_delta,
        "v14_minus_base_nll": base_delta,
        "top1_change_percentage_points_vs_base": 100 * (metrics["v14_actual"]["top1"] - metrics["base"]["top1"]),
        "top5_change_percentage_points_vs_base": 100 * (metrics["v14_actual"]["top5"] - metrics["base"]["top5"]),
        "reported_base_delta_ci95": reported_ci,
        "reported_base_delta_ci_contains_zero": reported_ci[0] <= 0 <= reported_ci[1],
        "reported_ci95_actual_minus_rolled": source["arms"]["v14"]["actual_vs_rolled_registration"]["ci95"],
        "thresholds": {"maximum_nll_delta": 0.02, "minimum_utility_delta": 0.005},
        "conditions": conditions, "escalate": escalate,
        "decision": source["decision"], "ci_reproduced": False,
        "split_membership_certified": False, "new_fit": False,
        "new_domain_predictions": False, "holdout_access": False,
        "scope": "saved aggregate arithmetic and frozen gate only; no training, bootstrap rerun or independent split certification"
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    result = verify(Path(args.input).read_bytes())
    Path(args.output).write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({key: result[key] for key in ("status", "v14_minus_base_nll",
                     "v14_minus_standard_actual_nll", "v14_minus_standard_registration_utility",
                     "conditions", "escalate")}))


if __name__ == "__main__":
    main()
