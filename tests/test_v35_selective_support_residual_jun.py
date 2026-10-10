from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "experiments" / "run_v35_selective_support_residual_jun.py"
spec = importlib.util.spec_from_file_location("v35_ssr", SCRIPT)
v35 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v35)


def test_unanimous_zero_variance_correction_is_half_strength():
    base = np.array([1.0, 2.0, 3.0, 4.0])
    members = np.array([
        [1.0, 2.4, 3.0, 4.0],
        [1.0, 2.4, 3.0, 4.0],
        [1.0, 2.4, 3.0, 4.0],
    ])
    pred, eligible, mean, sd = v35.selective_prediction(base, members, [1, 2])
    assert eligible.tolist() == [True, False]
    assert pred[1] == 2.2
    assert pred[2] == 3.0
    assert np.isclose(mean[0], 0.4)
    assert sd[0] == 0.0


def test_sign_disagreement_forces_abstention():
    base = np.zeros(3)
    members = np.array([[0.0, 1.0, 0.0], [0.0, 0.8, 0.0], [0.0, -0.2, 0.0]])
    pred, eligible, _, _ = v35.selective_prediction(base, members, [1])
    assert eligible.tolist() == [False]
    np.testing.assert_array_equal(pred, base)


def test_two_sigma_gate_can_abstain_even_with_same_sign():
    base = np.zeros(3)
    members = np.array([[0.0, 0.1, 0.0], [0.0, 0.2, 0.0], [0.0, 1.0, 0.0]])
    pred, eligible, mean, sd = v35.selective_prediction(base, members, [1])
    assert np.all(members[:, 1] > 0)
    assert abs(mean[0]) < v35.Z_GATE * sd[0]
    assert eligible.tolist() == [False]
    assert pred[1] == 0.0


def test_non_evaluation_entries_are_never_changed():
    base = np.arange(6, dtype=float)
    members = np.stack([base + 2.0, base + 2.0, base + 2.0])
    pred, eligible, _, _ = v35.selective_prediction(base, members, [1, 4])
    assert eligible.tolist() == [True, True]
    assert pred[1] == base[1] + 1.0
    assert pred[4] == base[4] + 1.0
    for idx in [0, 2, 3, 5]:
        assert pred[idx] == base[idx]


def test_geometry_mismatch_rejected():
    base = np.zeros(5)
    bad = np.zeros((2, 5))
    try:
        v35.selective_prediction(base, bad, [1, 2])
    except ValueError:
        pass
    else:
        raise AssertionError("expected ValueError")
