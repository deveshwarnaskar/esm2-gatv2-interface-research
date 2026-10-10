from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "experiments" / "run_v49_regime_adaptive_selector.py"
spec = importlib.util.spec_from_file_location("v49_ra_sact", SCRIPT)
v49 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v49)


def test_v39_gate_constants_are_frozen():
    assert v49.MANTEL_PERMUTATIONS == 5000
    assert v49.MANTEL_ALPHA == 0.05
    assert v49.SEED == 20261010


def test_landscape_distance_is_symmetric_and_rank_based():
    x = np.array([
        [0.0, 1.0, 2.0, 3.0],
        [0.0, 2.0, 4.0, 6.0],
        [3.0, 2.0, 1.0, 0.0],
    ])
    D = v49.landscape_distance_matrix(x)
    assert D.shape == (3, 3)
    assert np.allclose(D, D.T)
    assert np.allclose(np.diag(D), 0.0)
    assert np.isclose(D[0, 1], 0.0)
    assert np.isclose(D[0, 2], 2.0)


def test_upper_triangle_order_is_deterministic():
    D = np.array([[0.0, 1.0, 2.0], [1.0, 0.0, 3.0], [2.0, 3.0, 0.0]])
    assert np.array_equal(v49.upper_triangle(D), np.array([1.0, 2.0, 3.0]))


def _rank(score):
    return [{"inner_macro_spearman": float(score)}]


def test_gate_off_forces_exact_acst_family_even_if_sact_inner_score_is_higher():
    chosen = v49.choose_union(
        {"eligible": False},
        ("FULL_RIDGE", 1.0),
        _rank(0.50),
        (10.0, 4.0),
        _rank(0.90),
    )
    assert chosen == {
        "family": "ACST",
        "kind": "FULL_RIDGE",
        "parameter": 1.0,
        "inner_macro_spearman": 0.50,
    }


def test_gate_on_allows_sequence_family_only_when_inner_score_is_strictly_better():
    chosen = v49.choose_union(
        {"eligible": True},
        ("SOFTMAX", 10.0),
        _rank(0.70),
        (10.0, 4.0),
        _rank(0.71),
    )
    assert chosen["family"] == "SACT"
    assert chosen["tau"] == 10.0
    assert chosen["beta"] == 4.0


def test_exact_inner_tie_is_conservatively_broken_toward_acst():
    chosen = v49.choose_union(
        {"eligible": True},
        ("KNN", 3.0),
        _rank(0.70),
        (1.0, 8.0),
        _rank(0.70),
    )
    assert chosen["family"] == "ACST"


def test_mantel_gate_is_deterministic_for_fixed_seed():
    profiles = np.array([
        [0.0, 1.0, 2.0, 3.0, 4.0],
        [0.0, 1.0, 3.0, 2.0, 4.0],
        [4.0, 3.0, 2.0, 1.0, 0.0],
        [4.0, 2.0, 3.0, 1.0, 0.0],
        [1.0, 0.0, 4.0, 3.0, 2.0],
    ])
    D = v49.landscape_distance_matrix(profiles)
    a = v49.mantel_regime_gate(D, profiles, seed=123, permutations=100)
    b = v49.mantel_regime_gate(D, profiles, seed=123, permutations=100)
    assert a == b
    assert a["rho"] > 0
    assert 0 < a["p_one_sided"] <= 1
    assert a["permutations"] == 100
