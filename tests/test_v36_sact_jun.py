from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "experiments" / "run_v36_sact_jun.py"
spec = importlib.util.spec_from_file_location("v36_sact", SCRIPT)
v36 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v36)


def toy_Y(seed=5):
    rng = np.random.default_rng(seed)
    return rng.normal(size=(8, 30))


def toy_ctx(Y):
    src = np.array([0,1,2,3,4,5], dtype=int)
    anchors = tuple(range(12))
    return {"src": src, "anchors": anchors, "eval_idx": np.arange(12, 30), "mu": Y[src].mean(axis=0)}


def test_levenshtein_known_cases():
    assert v36.levenshtein("ABC", "ABC") == 0
    assert v36.levenshtein("ABC", "AB") == 1
    assert v36.levenshtein("ABC", "ADC") == 1
    assert v36.levenshtein("", "ABC") == 3


def test_normalized_sequence_distance_is_symmetric_and_bounded():
    a, b = "ACDEFG", "ACXEF"
    d1 = v36.normalized_sequence_distance(a, b)
    d2 = v36.normalized_sequence_distance(b, a)
    assert d1 == d2
    assert 0 <= d1 <= 1
    assert v36.normalized_sequence_distance(a, a) == 0


def test_sequence_matrix_integrity():
    targets = ["A", "B", "C"]
    seqs = {"A":"AAAA", "B":"AAAT", "C":"TTTT"}
    D = v36.sequence_distance_matrix(targets, seqs)
    assert D.shape == (3,3)
    np.testing.assert_allclose(D, D.T, atol=0, rtol=0)
    np.testing.assert_allclose(np.diag(D), 0, atol=0, rtol=0)


def test_beta_zero_ignores_sequence_distances():
    Y = toy_Y()
    ctx = toy_ctx(Y)
    D1 = np.zeros((8,8), dtype=float)
    D2 = np.arange(64, dtype=float).reshape(8,8) / 64.0
    p1 = v36.predict_sact((1.0, 0.0), Y, 6, ctx, D1)
    p2 = v36.predict_sact((1.0, 0.0), Y, 6, ctx, D2)
    np.testing.assert_allclose(p1, p2, atol=1e-12, rtol=0)


def test_candidate_grid_frozen():
    assert len(v36.CANDIDATES) == 28
    assert (0.1, 0.0) in v36.CANDIDATES
    assert (100.0, 16.0) in v36.CANDIDATES
