import copy

import torch
import pytest

from scripts.analyze_successor_mechanism_pilot import analyze
from scripts.run_successor_mechanism_pilot import (
    ARMS,
    SEEDS,
    assert_training_authorized,
    evaluate_record,
    record_inputs,
)
from interface_esm.counterfactual_residual import GeometricInterfaceResidual


def synthetic_cache_row():
    return {
        "example_id": "dockground_set2:test",
        "pdb_id": "test",
        "family_id": "fam",
        "split": "train",
        "target_sequence": "ACD",
        "base_log_probs": torch.log_softmax(torch.randn(2, 20), -1).tolist(),
        "native_tokens": [0, 1],
        "target_ca": [[0.0, 0.0, 0.0], [20.0, 0.0, 0.0], [4.0, 0.0, 0.0]],
        "wrong_target_ca": [[30.0, 0.0, 0.0], [20.0, 0.0, 0.0], [24.0, 0.0, 0.0]],
        "binder_design_ca": [[2.0, 0.0, 0.0], [22.0, 0.0, 0.0]],
    }


def test_cached_record_builds_matched_native_wrong_and_null_conditions():
    row = synthetic_cache_row()
    base, tokens, target, null_target, native_graph, wrong_graph = record_inputs(row)
    assert base.shape == (2, 20)
    assert tokens.shape == (2,)
    assert target.shape == null_target.shape == (3, 20)
    assert native_graph.n_binder == wrong_graph.n_binder == 2
    assert not torch.equal(target, null_target)

    torch.manual_seed(7)
    model = GeometricInterfaceResidual(20, 20, 16, hidden_dim=64, detach_base=True)
    out = evaluate_record(model, row, beta=1.0)
    assert out["n_design"] == 2
    assert out["no_cross_edge_exact_zero"] is True


def synthetic_results(cf_delta=0.3, no_cf_delta=0.1):
    results = {}
    families = ["f0", "f1", "f2", "f3", "f4", "f5"]
    examples = [("e0a", "f0"), ("e0b", "f0")] + [(f"e{i}", families[i]) for i in range(1, 6)]
    for arm in ARMS:
        for seed in SEEDS:
            delta = cf_delta if arm == "counterfactual" else no_cf_delta
            development = []
            for example_id, family_id in examples:
                development.append({
                    "example_id": example_id,
                    "pdb_id": example_id,
                    "family_id": family_id,
                    "n_design": 2,
                    "delta_pose": delta,
                    "native_utility": 0.4 if arm == "counterfactual" else 0.2,
                    "wrong_utility": (0.4 if arm == "counterfactual" else 0.2) - delta,
                    "null_utility": 0.1,
                    "target_identity_drop": 0.3 if arm == "counterfactual" else 0.1,
                    "native_ce": 2.0,
                    "counterfactual_loss": 0.0,
                    "target_identity_loss": 0.0,
                    "no_cross_edge_exact_zero": True,
                })
            results[(arm, seed)] = {
                "arm": arm,
                "seed": seed,
                "development": development,
                "scope": {
                    "development_evaluations": 1,
                    "original_pr5_validation_used": False,
                    "original_final_holdout_used": False,
                },
            }
    return results


def test_frozen_analysis_passes_only_when_all_predeclared_gates_hold():
    summary = analyze(synthetic_results())
    assert summary["all_gates_met"] is True
    assert summary["positive_component_count"] == 6
    assert all(summary["gates"].values())


def test_frozen_analysis_stops_when_counterfactual_does_not_beat_control():
    summary = analyze(synthetic_results(cf_delta=0.1, no_cf_delta=0.2))
    assert summary["all_gates_met"] is False
    assert summary["gates"]["counterfactual_exceeds_no_cf"] is False
    assert summary["decision_status"] == "STOP_MECHANISM_SCALE_UP"


def test_frozen_analysis_rejects_seed_selection_by_requiring_all_seed_means_positive():
    results = synthetic_results()
    bad = copy.deepcopy(results[("counterfactual", 27)])
    for row in bad["development"]:
        row["delta_pose"] = -0.1
    results[("counterfactual", 27)] = bad
    summary = analyze(results)
    assert summary["gates"]["all_counterfactual_seed_means_positive"] is False
    assert summary["all_gates_met"] is False


def test_v0_real_training_is_fail_closed_by_collision_status():
    with pytest.raises(RuntimeError, match="paused by the exact-mechanism collision audit"):
        assert_training_authorized()
