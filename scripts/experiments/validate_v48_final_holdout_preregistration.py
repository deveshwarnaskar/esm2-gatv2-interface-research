#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path
from typing import Any

PLACEHOLDER = "__UNRESOLVED__"
SHA40 = re.compile(r"^[0-9a-f]{40}$")
ALLOWED_SELECTION_MODES = {"FIXED_HYPERPARAMETERS", "TRAINING_ONLY_SELECTION"}
ALLOWED_DIRECTIONS = {"HIGHER_IS_BETTER", "LOWER_IS_BETTER"}
ALLOWED_R_RESOLUTIONS = {"PASS", "FAIL", "SCIENTIFIC_ABORT"}


class ValidationError(ValueError):
    pass


def _collect_placeholders(value: Any, path: str = "$") -> list[str]:
    found: list[str] = []
    if isinstance(value, dict):
        for key, child in value.items():
            found.extend(_collect_placeholders(child, f"{path}.{key}"))
    elif isinstance(value, list):
        for i, child in enumerate(value):
            found.extend(_collect_placeholders(child, f"{path}[{i}]"))
    elif isinstance(value, str) and PLACEHOLDER in value:
        found.append(path)
    return found


def _require(condition: bool, message: str, errors: list[str]) -> None:
    if not condition:
        errors.append(message)


def _nonempty_string(value: Any) -> bool:
    return isinstance(value, str) and bool(value.strip()) and PLACEHOLDER not in value


def validate_registration(doc: dict[str, Any]) -> list[str]:
    errors: list[str] = []

    placeholders = _collect_placeholders(doc)
    if placeholders:
        errors.append("unresolved placeholders at: " + ", ".join(placeholders))

    _require(doc.get("schema_version") == 1, "schema_version must equal 1", errors)
    _require(doc.get("status") == "FROZEN_READY_TO_EXECUTE", "status must be FROZEN_READY_TO_EXECUTE", errors)
    _require(doc.get("protected_final_holdout_sealed") is True, "protected_final_holdout_sealed must be true before execution", errors)
    _require(doc.get("r1_v42_resolution") in ALLOWED_R_RESOLUTIONS, "R1/V42 must be resolved prospectively", errors)
    _require(doc.get("r2_v44_resolution") in ALLOWED_R_RESOLUTIONS, "R2/V44 must be resolved prospectively", errors)

    identity = doc.get("identity", {})
    _require(_nonempty_string(identity.get("final_method_name")), "final method name is required", errors)
    _require(_nonempty_string(identity.get("implementation_branch")), "implementation branch is required", errors)
    _require(isinstance(identity.get("implementation_commit_sha"), str) and bool(SHA40.fullmatch(identity["implementation_commit_sha"])), "implementation_commit_sha must be an exact lowercase 40-hex SHA", errors)
    _require(isinstance(identity.get("selection_evidence_checkpoints"), list) and len(identity["selection_evidence_checkpoints"]) > 0, "at least one selection evidence checkpoint is required", errors)
    _require(identity.get("holdout_not_used_for_selection_attestation") is True, "holdout-not-used-for-selection attestation must be true", errors)

    data = doc.get("data", {})
    _require(_nonempty_string(data.get("dataset_identifier")), "dataset identifier is required", errors)
    _require(isinstance(data.get("immutable_source_refs"), list) and len(data["immutable_source_refs"]) > 0, "at least one immutable source reference is required", errors)
    _require(_nonempty_string(data.get("cohort_rule")), "cohort rule is required", errors)
    _require(_nonempty_string(data.get("identity_mapping_rule")), "identity mapping rule is required", errors)
    _require(isinstance(data.get("preprocessing_code_sha"), str) and bool(SHA40.fullmatch(data["preprocessing_code_sha"])), "preprocessing_code_sha must be an exact lowercase 40-hex SHA", errors)

    access = doc.get("access_regime", {})
    _require(_nonempty_string(access.get("source_information")), "source-information contract is required", errors)
    budget = access.get("target_calibration_budget")
    _require((isinstance(budget, int) and not isinstance(budget, bool) and budget >= 0) or (isinstance(budget, dict) and len(budget) > 0), "target calibration budget must be a nonnegative integer or explicit nonempty mapping", errors)
    _require(_nonempty_string(access.get("calibration_selection_rule")), "calibration selection rule is required", errors)
    _require(access.get("calibration_evaluation_disjoint") is True, "calibration/evaluation disjointness must be true", errors)
    _require(_nonempty_string(access.get("auxiliary_gate_rule")), "auxiliary gate rule is required (use NOT_APPLICABLE if none)", errors)
    _require(_nonempty_string(access.get("fallback_rule")), "fallback rule is required (use NOT_APPLICABLE if none)", errors)

    selection = doc.get("model_selection", {})
    mode = selection.get("mode")
    _require(mode in ALLOWED_SELECTION_MODES, f"model-selection mode must be one of {sorted(ALLOWED_SELECTION_MODES)}", errors)
    _require(selection.get("protected_evaluation_labels_available_to_selection") is False, "protected evaluation labels must be unavailable to model selection", errors)
    if mode == "FIXED_HYPERPARAMETERS":
        _require(isinstance(selection.get("fixed_hyperparameters"), dict) and len(selection["fixed_hyperparameters"]) > 0, "fixed mode requires nonempty fixed_hyperparameters", errors)
        _require(_nonempty_string(selection.get("training_only_selection_rule")), "fixed mode must explicitly state training-only selection rule as NOT_APPLICABLE or equivalent", errors)
    elif mode == "TRAINING_ONLY_SELECTION":
        _require(isinstance(selection.get("training_only_candidate_grid"), list) and len(selection["training_only_candidate_grid"]) > 0, "training-only selection requires a nonempty frozen candidate grid", errors)
        _require(_nonempty_string(selection.get("training_only_selection_rule")), "training-only selection rule is required", errors)

    baselines = doc.get("baselines", {})
    _require(_nonempty_string(baselines.get("primary_matched_access_baseline")), "primary matched-access baseline is required", errors)
    _require(_nonempty_string(baselines.get("zero_target_baseline")), "zero-target baseline must be named or explicitly NOT_APPLICABLE", errors)

    metrics = doc.get("metrics", {})
    _require(_nonempty_string(metrics.get("primary_metric")), "primary metric is required", errors)
    _require(metrics.get("primary_direction") in ALLOWED_DIRECTIONS, f"primary direction must be one of {sorted(ALLOWED_DIRECTIONS)}", errors)
    _require(_nonempty_string(metrics.get("macro_averaging_rule")), "macro averaging rule is required", errors)
    _require(_nonempty_string(metrics.get("missing_value_rule")), "missing-value rule is required", errors)

    stats = doc.get("statistics", {})
    _require(_nonempty_string(stats.get("resampling_unit")), "resampling unit is required", errors)
    _require(isinstance(stats.get("repetitions"), int) and not isinstance(stats.get("repetitions"), bool) and stats["repetitions"] >= 1000, "statistical repetitions must be an integer >= 1000", errors)
    _require(isinstance(stats.get("seed"), int) and not isinstance(stats.get("seed"), bool), "statistical seed must be an integer", errors)
    _require(_nonempty_string(stats.get("paired_comparison")), "paired comparison definition is required", errors)
    level = stats.get("confidence_level")
    _require(isinstance(level, (int, float)) and not isinstance(level, bool) and 0 < float(level) < 1, "confidence_level must be numeric in (0,1)", errors)
    _require(_nonempty_string(stats.get("tie_handling")), "tie handling is required", errors)

    decision = doc.get("decision", {})
    for key in ("pass_rule", "inconclusive_rule", "fail_rule", "integrity_abort_rule"):
        _require(_nonempty_string(decision.get(key)), f"decision.{key} is required", errors)

    execution = doc.get("execution", {})
    required_true = (
        "one_shot",
        "raw_outputs_saved_before_interpretation",
        "rerun_only_for_documented_non_scientific_integrity_failure",
        "post_result_retuning_forbidden",
    )
    for key in required_true:
        _require(execution.get(key) is True, f"execution.{key} must be true", errors)

    # Explicit anti-leakage invariants: these keys, if supplied, may never be truthy.
    forbidden_truthy = (
        "holdout_used_for_hyperparameter_selection",
        "holdout_used_for_metric_selection",
        "holdout_used_for_cohort_selection",
        "holdout_used_for_threshold_selection",
    )
    for key in forbidden_truthy:
        if key in doc:
            _require(doc[key] is False, f"{key} must be false", errors)

    return errors


def assert_valid_registration(doc: dict[str, Any]) -> None:
    errors = validate_registration(doc)
    if errors:
        raise ValidationError("\n".join(f"- {e}" for e in errors))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("path", type=Path)
    ap.add_argument("--expect-invalid-template", action="store_true")
    args = ap.parse_args()

    doc = json.loads(args.path.read_text(encoding="utf-8"))
    errors = validate_registration(doc)
    if args.expect_invalid_template:
        if not errors:
            raise SystemExit("template unexpectedly validates as executable")
        print(f"Template correctly rejected with {len(errors)} validation errors.")
        return
    if errors:
        print("Final-holdout preregistration INVALID:")
        for error in errors:
            print(f"- {error}")
        raise SystemExit(2)
    print("Final-holdout preregistration VALID and ready for one-shot execution.")


if __name__ == "__main__":
    main()
