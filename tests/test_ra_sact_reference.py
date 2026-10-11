from __future__ import annotations

import numpy as np

from interface_esm.acst import centered_calibration_mse as acst_centered_mse
from interface_esm.ra_sact import (
    SACTCandidate,
    SACTMode,
    apply_family_decision,
    centered_calibration_mse,
    choose_family,
    mantel_regime_gate,
    normalized_sequence_distance,
    predict_sact,
    raw_calibration_mse,
    sact_source_weights,
)


def _fixture():
    x = np.array(
        [
            [0.0, 2.0, 1.0, 4.0, 3.0],
            [2.0, 3.0, 0.0, 2.0, 5.0],
            [5.0, 4.0, 3.0, 1.0, 0.0],
        ],
        dtype=float,
    )
    idx = np.array([0, 1, 3])
    target = np.array([1.0, 2.5, 3.0])
    dseq = np.array([0.1, 0.3, 0.8])
    return x, idx, target, dseq


def test_centered_calibration_matches_existing_acst_reference():
    x, idx, target, _ = _fixture()
    assert np.array_equal(
        centered_calibration_mse(x, target, idx),
        acst_centered_mse(x, target, idx),
    )


def test_historical_jun_mode_is_raw_mse_divisor_formula():
    x, idx, target, dseq = _fixture()
    c = SACTCandidate(10.0, 4.0)
    d = raw_calibration_mse(x, target, idx)
    z = -d / c.scale - c.beta * dseq
    z -= z.max()
    expected_w = np.exp(z) / np.exp(z).sum()
    got_w = sact_source_weights(
        x, target, idx, dseq, c, mode=SACTMode.HISTORICAL_JUN_RAW_DIVISOR
    )
    assert np.array_equal(got_w, expected_w)
    assert np.array_equal(
        predict_sact(x, target, idx, dseq, c, mode=SACTMode.HISTORICAL_JUN_RAW_DIVISOR),
        expected_w @ x,
    )


def test_historical_sh3_mode_is_centered_mse_multiplier_formula():
    x, idx, target, dseq = _fixture()
    c = SACTCandidate(10.0, 4.0)
    d = centered_calibration_mse(x, target, idx)
    z = -c.scale * d - c.beta * dseq
    z -= z.max()
    expected_w = np.exp(z) / np.exp(z).sum()
    got_w = sact_source_weights(
        x, target, idx, dseq, c, mode=SACTMode.HISTORICAL_SH3_CENTERED_MULTIPLIER
    )
    assert np.array_equal(got_w, expected_w)


def test_canonical_mode_is_centered_mse_divisor_formula():
    x, idx, target, dseq = _fixture()
    c = SACTCandidate(0.1, 4.0)
    d = centered_calibration_mse(x, target, idx)
    z = -d / c.scale - c.beta * dseq
    z -= z.max()
    expected_w = np.exp(z) / np.exp(z).sum()
    got_w = sact_source_weights(
        x, target, idx, dseq, c, mode=SACTMode.CANONICAL_CENTERED_DIVISOR
    )
    assert np.array_equal(got_w, expected_w)


def test_three_modes_are_not_silently_conflated():
    x, idx, target, dseq = _fixture()
    c = SACTCandidate(10.0, 4.0)
    jun = predict_sact(x, target, idx, dseq, c, mode=SACTMode.HISTORICAL_JUN_RAW_DIVISOR)
    sh3 = predict_sact(x, target, idx, dseq, c, mode=SACTMode.HISTORICAL_SH3_CENTERED_MULTIPLIER)
    canonical = predict_sact(x, target, idx, dseq, c, mode=SACTMode.CANONICAL_CENTERED_DIVISOR)
    assert not np.array_equal(jun, sh3)
    assert not np.array_equal(jun, canonical)
    assert not np.array_equal(sh3, canonical)


def test_family_rule_requires_gate_and_strict_sact_advantage():
    assert choose_family(gate_eligible=False, acst_inner_score=0.5, sact_inner_score=0.7).selected_family == "ACST"
    assert choose_family(gate_eligible=True, acst_inner_score=0.5, sact_inner_score=0.5).selected_family == "ACST"
    assert choose_family(gate_eligible=True, acst_inner_score=0.5, sact_inner_score=0.500001).selected_family == "SACT"


def test_acst_fallback_is_exact_copy_not_blend():
    ac = np.array([0.1, -0.2, 4.0], dtype=np.float64)
    sa = np.array([9.0, 9.0, 9.0], dtype=np.float64)
    d = choose_family(gate_eligible=False, acst_inner_score=0.1, sact_inner_score=1.0)
    out = apply_family_decision(ac, sa, d)
    assert np.array_equal(out, ac)


def test_sequence_distance_matches_unit_cost_normalized_levenshtein():
    assert normalized_sequence_distance("AAAA", "AAAT") == 0.25
    assert normalized_sequence_distance("", "") == 0.0


def test_source_only_gate_returns_deterministic_record():
    seqs = ["AAAA", "AAAT", "TTTT", "TTTA"]
    profiles = np.array(
        [
            [0.0, 1.0, 2.0, 3.0],
            [0.0, 1.1, 2.0, 2.9],
            [3.0, 2.0, 1.0, 0.0],
            [2.9, 2.0, 1.1, 0.0],
        ],
        dtype=float,
    )
    a = mantel_regime_gate(seqs, profiles, permutations=99, seed=7)
    b = mantel_regime_gate(seqs, profiles, permutations=99, seed=7)
    assert a == b
    assert a.permutations == 99
    assert 0.0 < a.p_one_sided <= 1.0
