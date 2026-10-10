from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "experiments" / "run_v32_diverse_calibration_pard3.py"
spec = importlib.util.spec_from_file_location("v32_dcal", SCRIPT)
v32 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v32)


def toy(seed: int = 3) -> np.ndarray:
    rng = np.random.default_rng(seed)
    latent = rng.normal(size=(12, 4)) @ rng.normal(size=(4, 40))
    return latent + 0.02 * rng.normal(size=(12, 40))


def test_diverse_probes_exact_budget_unique_and_deterministic():
    x = toy()
    a = v32.diverse_probes(x, 7)
    b = v32.diverse_probes(x, 7)
    assert np.array_equal(a, b)
    assert len(a) == 7
    assert len(np.unique(a)) == 7


def test_first_probe_matches_highest_variance():
    x = toy()
    got = v32.diverse_probes(x, 5)
    expected = int(np.argmax(np.var(x, axis=0)))
    assert got[0] == expected


def test_second_probe_can_reject_redundant_high_variance_column():
    # columns 0 and 1 are nearly the same high-variance direction; column 2 adds a new direction.
    t = np.linspace(-3, 3, 12)
    u = np.asarray([1, -1] * 6, dtype=float)
    x = np.column_stack([t, 0.99 * t, 0.7 * u, np.zeros_like(t)])
    got = v32.diverse_probes(x, 2)
    assert got[0] == 0
    assert got[1] == 2


def test_invalid_budget_rejected():
    x = toy()
    with pytest.raises(ValueError):
        v32.diverse_probes(x, 0)
    with pytest.raises(ValueError):
        v32.diverse_probes(x, x.shape[1] + 1)


def test_custom_expert_selector_returns_known_expert():
    x = toy()
    choice, ranking = v32.choose_expert_with_probes(x, v32.diverse_probes)
    assert choice in v32.v.default_experts()
    assert len(ranking) == len(v32.v.default_experts())
