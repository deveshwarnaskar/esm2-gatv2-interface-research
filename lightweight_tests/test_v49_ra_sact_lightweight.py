from __future__ import annotations

import inspect
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

import v49_ra_sact_reference as ra


def _fixture():
    rng = np.random.default_rng(4901)
    n_sources = 6
    n_features = 28
    base = rng.normal(size=n_features)
    source_profiles = (
        base[None, :]
        + rng.normal(scale=0.15, size=(n_sources, 1))
        + rng.normal(scale=0.10, size=(n_sources, n_features))
    )
    source_sequences = [
        "ACDEFGHIKLMNPQRSTVWY",
        "ACDEFGHIKLMNPQRSAVWY",
        "ACDEFGHIKLMNPQRTTVWY",
        "ACDEYGHIKLMNPQRSTVWY",
        "ACDEFGHIKLMNPQRSTAWY",
        "ACDEFGHIKLMNPQKSTVWY",
    ]
    target_full = base + rng.normal(scale=0.11, size=n_features)
    target_sequence = "ACDEFGHIKLMNPQRSTVWF"
    return source_profiles, source_sequences, target_full, target_sequence


def test_lightweight_source_policy_and_prediction_are_finite():
    source_profiles, source_sequences, target_full, target_sequence = _fixture()
    policy = ra.fit_source_policy(
        source_profiles,
        source_sequences,
        gate_seed=123,
        gate_permutations=50,
    )
    calibration = target_full[np.asarray(policy.anchors, dtype=int)]
    pred = ra.predict_unseen_target(
        policy,
        source_profiles,
        target_sequence,
        calibration,
    )
    assert pred.shape == (source_profiles.shape[1],)
    assert np.isfinite(pred).all()
    assert len(policy.anchors) == ra.ANCHORS
    assert set(policy.anchors).isdisjoint(set(policy.eval_indices))


def test_source_policy_fit_api_cannot_accept_target_outcomes():
    params = inspect.signature(ra.fit_source_policy).parameters
    forbidden = {
        "target_outcomes",
        "target_evaluation",
        "evaluation_labels",
        "target_calibration",
        "target_sequence",
    }
    assert forbidden.isdisjoint(params)


def test_prediction_requires_only_frozen_calibration_values():
    source_profiles, source_sequences, target_full, target_sequence = _fixture()
    policy = ra.fit_source_policy(
        source_profiles,
        source_sequences,
        gate_seed=456,
        gate_permutations=50,
    )
    calibration = target_full[np.asarray(policy.anchors, dtype=int)]
    pred1 = ra.predict_unseen_target(policy, source_profiles, target_sequence, calibration)
    pred2 = ra.predict_unseen_target(policy, source_profiles, target_sequence, calibration.copy())
    np.testing.assert_allclose(pred1, pred2, rtol=0, atol=0)


def test_wrong_calibration_length_is_rejected():
    source_profiles, source_sequences, target_full, target_sequence = _fixture()
    policy = ra.fit_source_policy(
        source_profiles,
        source_sequences,
        gate_seed=789,
        gate_permutations=25,
    )
    calibration = target_full[np.asarray(policy.anchors, dtype=int)]
    try:
        ra.predict_unseen_target(policy, source_profiles, target_sequence, calibration[:-1])
    except ValueError as exc:
        assert "calibration" in str(exc).lower()
    else:
        raise AssertionError("wrong calibration length should be rejected")
