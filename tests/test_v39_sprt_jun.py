from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np

P = Path(__file__).resolve().parents[1] / "scripts/experiments/run_v39_sprt_jun.py"
spec = importlib.util.spec_from_file_location("v39_sprt", P)
v39 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v39)


def test_stable_softmax_uniform_for_zero_logits():
    w = v39.stable_softmax(np.zeros(5, dtype=float))
    assert np.allclose(w, np.full(5, 0.2))


def test_centered_residuals_have_uniform_null_direction():
    Y = np.asarray([[0., 2., 4.], [2., 4., 6.], [4., 6., 8.]])
    mu = Y.mean(axis=0)
    residual = Y - mu[None, :]
    assert np.allclose(np.full(3, 1 / 3) @ residual, 0.0, atol=1e-12)


def test_beta_zero_exactly_matches_v25_full_ridge_prediction():
    Y = np.asarray([
        [0., 1., 2., 3.],
        [1., 2., 3., 4.],
        [2., 1., 4., 3.],
        [1.5, 1.5, 3.5, 3.5],
    ])
    src = np.asarray([0, 1, 2], dtype=int)
    mu = Y[src].mean(axis=0)
    residual = Y[src] - mu[None, :]
    ctx = {
        "src": src,
        "mu": mu,
        "residual": residual,
        "anchors": (0, 1),
        "eval_idx": np.asarray([2, 3], dtype=int),
    }
    D = np.zeros((4, 4), dtype=float)
    got, _, _ = v39.predict_sprt((1.0, 0.0), Y, 3, ctx, D)
    expected = v39.v25.predict_simple(("FULL_RIDGE", 1.0), Y, Y[3], ctx)
    assert np.allclose(got, expected, atol=1e-12, rtol=0)


def test_positive_beta_changes_sequence_prior():
    Y = np.asarray([
        [0., 1., 2., 3.],
        [1., 2., 3., 4.],
        [2., 1., 4., 3.],
        [1.5, 1.5, 3.5, 3.5],
    ])
    src = np.asarray([0, 1, 2], dtype=int)
    mu = Y[src].mean(axis=0)
    ctx = {"src": src, "mu": mu, "anchors": (0, 1), "eval_idx": np.asarray([2, 3])}
    D = np.zeros((4, 4), dtype=float)
    D[3, src] = [0.0, 0.5, 1.0]
    _, _, w0 = v39.predict_sprt((1.0, 8.0), Y, 3, ctx, D)
    assert w0[0] > w0[1] > w0[2]


def test_candidate_grid_contains_beta_zero_for_every_ridge_lambda():
    for lam in v39.LAMBDAS:
        assert (lam, 0.0) in v39.CANDIDATES
