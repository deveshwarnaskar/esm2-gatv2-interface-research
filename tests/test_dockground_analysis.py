import importlib.util
from pathlib import Path

import numpy as np


SCRIPT = Path(__file__).parents[1] / "scripts" / "analyze_dockground_intervention.py"
SPEC = importlib.util.spec_from_file_location("analyze_dockground_intervention", SCRIPT)
analysis = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(analysis)


def test_collision_gate_requires_consistent_positive_complex_effect():
    summary = analysis.analyze(np.array([0.8, 0.7, 0.9, 0.6, 0.5, 1.0, 0.75, 0.65]))
    assert summary["baseline_collision_gate"]["met"]
    assert summary["bootstrap_95_interval"][0] > 0
    assert summary["positive_complex_fraction"] == 1.0


def test_mixed_effect_does_not_claim_baseline_collision():
    summary = analysis.analyze(np.array([0.2, -0.3, 0.1, -0.2, 0.0, 0.4, -0.1, 0.05]))
    assert not summary["baseline_collision_gate"]["met"]
    assert summary["bootstrap_95_interval"][0] <= 0


def test_analysis_is_deterministic():
    values = np.array([0.2, 0.1, -0.1, 0.3, 0.0, 0.4, -0.2, 0.15])
    first = analysis.analyze(values)
    second = analysis.analyze(values)
    assert first == second
