from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np

SCRIPT = Path(__file__).resolve().parents[1] / "scripts/experiments/run_v39_regime_gated_eact_pard3.py"
spec = importlib.util.spec_from_file_location("v39", SCRIPT)
v39 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v39)


def test_all_36_background_labels_match_frozen_sequence_mapping():
    seqs = v39.build_background_sequences()
    assert len(seqs) == 36
    assert len(set(seqs)) == 36
    assert all(len(s) == 93 for s in seqs)
    for label, seq in zip(v39.v29.CONTEXTS, seqs):
        m = v39.BACKGROUND_RE.fullmatch(label)
        assert m is not None
        wt, pos_text, mut = m.groups()
        pos = int(pos_text)
        # Experimental numbering omits initiator Met: Python index == experimental p.
        assert v39.WT_PARD3[pos] == wt
        assert seq[pos] == mut
        diffs = [i for i, (a, b) in enumerate(zip(v39.WT_PARD3, seq)) if a != b]
        assert diffs == [pos]


def test_cosine_distance_matrix_is_symmetric_and_zero_diagonal():
    E = np.asarray([[1.0, 0.0], [0.0, 1.0], [1.0, 1.0]], dtype=float)
    D = v39.cosine_distance_matrix(E)
    assert D.shape == (3, 3)
    assert np.allclose(D, D.T)
    assert np.allclose(np.diag(D), 0.0)
    assert np.all(D >= 0.0)
    assert np.all(D <= 2.0)


def test_mantel_gate_detects_perfect_training_only_correspondence():
    rng = np.random.default_rng(7)
    profiles = rng.normal(size=(8, 40))
    D_land = v39.landscape_distance_matrix(profiles)
    out = v39.mantel_regime_gate(D_land, profiles, seed=123, permutations=200)
    assert np.isclose(out["rho"], 1.0)
    assert out["p_one_sided"] < 0.05
    assert out["eligible"] is True


def test_mantel_gate_is_deterministic_for_fixed_seed():
    rng = np.random.default_rng(11)
    profiles = rng.normal(size=(7, 25))
    E = rng.normal(size=(7, 6))
    D = v39.cosine_distance_matrix(E)
    a = v39.mantel_regime_gate(D, profiles, seed=999, permutations=100)
    b = v39.mantel_regime_gate(D, profiles, seed=999, permutations=100)
    assert a == b


def test_eact_predict_returns_finite_full_profile():
    source = np.asarray(
        [
            [0.0, 1.0, 2.0, 3.0],
            [0.1, 0.9, 2.1, 2.8],
            [1.0, 0.0, 1.5, 3.5],
        ],
        dtype=float,
    )
    target_cal = np.asarray([0.05, 0.95], dtype=float)
    cal = np.asarray([0, 1], dtype=int)
    D = np.asarray(
        [
            [0.0, 0.2, 0.3, 0.1],
            [0.2, 0.0, 0.4, 0.2],
            [0.3, 0.4, 0.0, 0.7],
            [0.1, 0.2, 0.7, 0.0],
        ],
        dtype=float,
    )
    pred = v39.eact_predict(source, target_cal, cal, [0, 1, 2], 3, D, (10.0, 2.0))
    assert pred.shape == (4,)
    assert np.isfinite(pred).all()


def test_frozen_constants_match_preregistration():
    assert v39.MODEL_SHA256 == "46f002a9870c9bdecd0ea887acb1f9a38a6b561e8f8bf8a6990b679b9d31b928"
    assert v39.MANTEL_PERMUTATIONS == 5000
    assert v39.MANTEL_ALPHA == 0.05
    assert v39.REQUIRED_REGIME_CONTEXTS == 12
    assert v39.REQUIRED_EACT_CONTEXTS == 12
    assert v39.KAPPAS == (0.1, 1.0, 10.0, 100.0)
    assert v39.BETAS == (0.5, 1.0, 2.0, 4.0, 8.0, 16.0)
