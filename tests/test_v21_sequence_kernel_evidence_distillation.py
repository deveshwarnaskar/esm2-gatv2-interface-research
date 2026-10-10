from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "experiments" / "run_v21_sequence_kernel_evidence_distillation.py"
spec = importlib.util.spec_from_file_location("v21_sked", SCRIPT)
v21 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v21)


def test_candidate_grid_is_frozen_and_contains_fallbacks():
    assert v21.CANDIDATES[0][0] == "CONSENSUS"
    assert v21.CANDIDATES[-1][0] == "P0"
    assert len(v21.CANDIDATES) == 66


def test_normalize_rows_has_unit_norms():
    x = np.array([[3.0, 4.0], [1.0, -1.0]])
    z = v21.normalize_rows(x)
    np.testing.assert_allclose(np.linalg.norm(z, axis=1), np.ones(2), atol=1e-12)


def test_kernel_weights_sum_to_one_and_respect_topk():
    z = v21.normalize_rows(np.array([[1.0, 0.0], [0.9, 0.1], [0.0, 1.0], [1.0, 0.01]]))
    chosen, w, _ = v21.kernel_weights(0, [1, 2, 3], z, 2, 8.0)
    assert len(chosen) == 2
    assert set(chosen.tolist()) == {1, 3}
    np.testing.assert_allclose(w.sum(), 1.0, atol=1e-12)
    assert np.all(w > 0)


def test_uniform_consensus_is_exact_mean_before_zscore():
    y = np.zeros((1, 3, 20), dtype=float)
    inds = [1, 2, 3]
    y[0, 0, inds] = [1.0, 2.0, 3.0]
    y[0, 1, inds] = [2.0, 4.0, 6.0]
    y[0, 2, inds] = [4.0, 8.0, 12.0]
    pred, info = v21.experimental_score(
        y, 0, inds, 2, [0, 1], np.eye(3), ("CONSENSUS", 0, 0.0, 0.0)
    )
    expected = v21.zscore(np.array([1.5, 3.0, 4.5]))
    np.testing.assert_allclose(pred, expected, atol=1e-12)
    assert info["sources_used"] == 2


def test_full20_distribution_is_normalized():
    widx = 0
    inds = list(range(1, 20))
    p = v21.full20_distribution(np.linspace(-2.0, 2.0, 19), widx, inds)
    assert p.shape == (20,)
    assert np.all(p > 0)
    np.testing.assert_allclose(p.sum(), 1.0, atol=1e-12)
