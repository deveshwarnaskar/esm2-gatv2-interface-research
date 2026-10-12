#!/usr/bin/env python3
"""Minimal synthetic demo for the frozen V49 RA-SACT reference API.

This example uses no biological data and requires only NumPy plus the repository's
`src/v49_ra_sact_reference.py` module. It exercises the source-only fit followed by
unseen-target prediction from a frozen calibration panel.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

import v49_ra_sact_reference as ra


def main() -> None:
    rng = np.random.default_rng(49)
    n_sources = 6
    n_features = 30

    base = rng.normal(size=n_features)
    context_shift = rng.normal(scale=0.18, size=(n_sources, 1))
    interaction = rng.normal(scale=0.12, size=(n_sources, n_features))
    source_profiles = base[None, :] + context_shift + interaction

    source_sequences = [
        "ACDEFGHIKLMNPQRSTVWY",
        "ACDEFGHIKLMNPQRSAVWY",
        "ACDEFGHIKLMNPQRTTVWY",
        "ACDEYGHIKLMNPQRSTVWY",
        "ACDEFGHIKLMNPQRSTAWY",
        "ACDEFGHIKLMNPQKSTVWY",
    ]

    # Published V49 uses the default 5,000-permutation gate. The smaller value here
    # keeps this synthetic smoke demo fast and is not a scientific evaluation.
    policy = ra.fit_source_policy(
        source_profiles,
        source_sequences,
        gate_seed=49,
        gate_permutations=100,
    )

    target_full = base + 0.07 + rng.normal(scale=0.10, size=n_features)
    target_calibration = target_full[np.asarray(policy.anchors, dtype=int)]
    target_sequence = "ACDEFGHIKLMNPQRSTVWF"

    prediction = ra.predict_unseen_target(
        policy,
        source_profiles,
        target_sequence,
        target_calibration,
    )

    print("chosen_family=", policy.chosen["family"])
    print("gate_eligible=", policy.gate["eligible"])
    print("n_anchors=", len(policy.anchors))
    print("prediction_shape=", prediction.shape)
    print("prediction_finite=", bool(np.isfinite(prediction).all()))


if __name__ == "__main__":
    main()
