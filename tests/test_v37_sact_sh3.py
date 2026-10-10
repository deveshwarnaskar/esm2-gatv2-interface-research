from __future__ import annotations
import importlib.util
from pathlib import Path
import numpy as np

P = Path(__file__).resolve().parents[1] / "scripts/experiments/run_v37_sact_sh3.py"
spec = importlib.util.spec_from_file_location("v37", P)
v37 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v37)


def test_levenshtein_and_normalized_distance():
    assert v37.levenshtein("ABC", "ABC") == 0
    assert v37.levenshtein("ABC", "ADC") == 1
    assert v37.normalized_distance("ABC", "ADC") == 1/3
    assert v37.normalized_distance("", "") == 0.0


def test_sequence_distance_matrix_is_symmetric():
    D = v37.sequence_distance_matrix(["AAAA", "AAAT", "TTTT"])
    assert D.shape == (3,3)
    assert np.allclose(D, D.T)
    assert np.allclose(np.diag(D), 0.0)


def test_beta_zero_exactly_recovers_v26_softmax():
    y = np.array([[0.,1.,2.,3.],[1.,2.,3.,4.],[2.,1.,4.,3.],[1.5,1.5,3.5,3.5]])
    src = np.array([0,1,2])
    ctx = {"src": src, "cal_flat": np.array([0,1]), "mu": y[src].mean(axis=0)}
    D = np.zeros((4,4), dtype=float)
    got = v37.predict_sact((10.0,0.0), y, y[3], ctx, D, 3)
    exp = v37.v26.predict_simple(("SOFTMAX",10.0), y, y[3], ctx)
    assert np.allclose(got, exp, atol=1e-12, rtol=0)


def test_positive_beta_changes_source_weighting_when_sequences_differ():
    y = np.array([[0.,0.,0.],[1.,1.,1.],[2.,2.,2.],[0.5,0.5,0.5]])
    src = np.array([0,1,2])
    ctx = {"src": src, "cal_flat": np.array([0]), "mu": y[src].mean(axis=0)}
    D = np.zeros((4,4), dtype=float); D[3,src] = [0.0,0.5,1.0]
    a = v37.predict_sact((0.1,0.0), y, y[3], ctx, D, 3)
    b = v37.predict_sact((0.1,8.0), y, y[3], ctx, D, 3)
    assert not np.allclose(a,b)


def test_candidate_grid_contains_exact_beta_zero_softmax_family():
    for k in v37.KAPPAS:
        assert (k,0.0) in v37.CANDIDATES
