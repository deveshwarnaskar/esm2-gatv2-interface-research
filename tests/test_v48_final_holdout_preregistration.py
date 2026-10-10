from __future__ import annotations

import copy
import importlib.util
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "experiments" / "validate_v48_final_holdout_preregistration.py"
TEMPLATE = ROOT / "configs" / "v48_final_holdout_preregistration.template.json"
spec = importlib.util.spec_from_file_location("v48_validator", SCRIPT)
v48 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v48)


def valid_fixture() -> dict:
    sha_a = "a" * 40
    sha_b = "b" * 40
    return {
        "schema_version": 1,
        "status": "FROZEN_READY_TO_EXECUTE",
        "protected_final_holdout_sealed": True,
        "r1_v42_resolution": "PASS",
        "r2_v44_resolution": "FAIL",
        "identity": {
            "final_method_name": "Example Frozen Method",
            "implementation_branch": "research/example-final",
            "implementation_commit_sha": sha_a,
            "selection_evidence_checkpoints": ["V42", "V44"],
            "holdout_not_used_for_selection_attestation": True,
        },
        "data": {
            "dataset_identifier": "protected-confirmation-cohort",
            "immutable_source_refs": ["doi:example", "sha256:example"],
            "cohort_rule": "frozen cohort rule",
            "identity_mapping_rule": "frozen identity mapping",
            "preprocessing_code_sha": sha_b,
            "transformed_input_hashes": ["sha256:input"],
        },
        "access_regime": {
            "source_information": "frozen sibling/context sources",
            "target_calibration_budget": 19,
            "calibration_selection_rule": "training-only fixed rule",
            "calibration_evaluation_disjoint": True,
            "auxiliary_channels": [],
            "auxiliary_gate_rule": "NOT_APPLICABLE",
            "fallback_rule": "NOT_APPLICABLE",
        },
        "model_selection": {
            "mode": "FIXED_HYPERPARAMETERS",
            "fixed_hyperparameters": {"tau": 10.0},
            "training_only_candidate_grid": [],
            "training_only_selection_rule": "NOT_APPLICABLE_FIXED_FROM_DEVELOPMENT",
            "protected_evaluation_labels_available_to_selection": False,
        },
        "baselines": {
            "primary_matched_access_baseline": "frozen matched baseline",
            "zero_target_baseline": "frozen consensus",
            "historical_comparators": [],
        },
        "metrics": {
            "primary_metric": "macro Spearman",
            "primary_direction": "HIGHER_IS_BETTER",
            "secondary_metrics": ["centered RMSE"],
            "macro_averaging_rule": "unweighted across held-out contexts",
            "missing_value_rule": "abort on unexpected missing evaluation value",
        },
        "statistics": {
            "resampling_unit": "held-out context",
            "repetitions": 20000,
            "seed": 20261010,
            "paired_comparison": "candidate minus matched baseline",
            "confidence_level": 0.95,
            "tie_handling": "standard average ranks",
        },
        "decision": {
            "pass_rule": "frozen positive superiority rule",
            "inconclusive_rule": "frozen interval-crossing rule",
            "fail_rule": "frozen negative rule",
            "integrity_abort_rule": "only provenance/implementation/integrity failure before scientific interpretation",
        },
        "execution": {
            "one_shot": True,
            "raw_outputs_saved_before_interpretation": True,
            "rerun_only_for_documented_non_scientific_integrity_failure": True,
            "post_result_retuning_forbidden": True,
        },
    }


class V48ValidatorTests(unittest.TestCase):
    def test_template_is_deliberately_not_executable(self):
        template = json.loads(TEMPLATE.read_text(encoding="utf-8"))
        errors = v48.validate_registration(template)
        self.assertTrue(errors)
        self.assertTrue(any("unresolved placeholders" in e for e in errors))

    def test_complete_safe_fixture_validates(self):
        self.assertEqual(v48.validate_registration(valid_fixture()), [])

    def test_protected_labels_cannot_be_available_to_selection(self):
        doc = valid_fixture()
        doc["model_selection"]["protected_evaluation_labels_available_to_selection"] = True
        errors = v48.validate_registration(doc)
        self.assertTrue(any("protected evaluation labels" in e for e in errors))

    def test_post_result_retuning_must_be_forbidden(self):
        doc = valid_fixture()
        doc["execution"]["post_result_retuning_forbidden"] = False
        errors = v48.validate_registration(doc)
        self.assertTrue(any("post_result_retuning_forbidden" in e for e in errors))

    def test_training_only_mode_requires_frozen_grid(self):
        doc = valid_fixture()
        doc["model_selection"]["mode"] = "TRAINING_ONLY_SELECTION"
        doc["model_selection"]["fixed_hyperparameters"] = {}
        doc["model_selection"]["training_only_candidate_grid"] = []
        doc["model_selection"]["training_only_selection_rule"] = "inner LOTO only"
        errors = v48.validate_registration(doc)
        self.assertTrue(any("candidate grid" in e for e in errors))

    def test_exact_commit_sha_required(self):
        doc = valid_fixture()
        doc["identity"]["implementation_commit_sha"] = "main"
        errors = v48.validate_registration(doc)
        self.assertTrue(any("40-hex SHA" in e for e in errors))

    def test_explicit_holdout_selection_flags_are_forbidden(self):
        for key in (
            "holdout_used_for_hyperparameter_selection",
            "holdout_used_for_metric_selection",
            "holdout_used_for_cohort_selection",
            "holdout_used_for_threshold_selection",
        ):
            doc = valid_fixture()
            doc[key] = True
            errors = v48.validate_registration(doc)
            self.assertTrue(any(key in e for e in errors))


if __name__ == "__main__":
    unittest.main(verbosity=2)
