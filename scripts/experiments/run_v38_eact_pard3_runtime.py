#!/usr/bin/env python3
"""Pre-score runtime correction for frozen V38.

The original V38 implementation referenced a helper that is not exported by the
V29 module. This wrapper changes only that helper call: it implements the exact
ACST centered-calibration MSE locally, then delegates the unchanged frozen V38
main routine. No protocol, grid, split, threshold, descriptor, or outer access
is changed.
"""
from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BASE_PATH = HERE / "run_v38_eact_pard3.py"
spec = importlib.util.spec_from_file_location("v38_frozen_base", BASE_PATH)
base = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(base)


def predict_esm_softmax(
    source: np.ndarray,
    target_calibration: np.ndarray,
    calibration: np.ndarray,
    distances: np.ndarray,
    tau: float,
    beta: float,
) -> np.ndarray:
    """Exact ACST SOFTMAX plus the frozen ESM context-distance term."""
    x = np.asarray(source, dtype=np.float64)
    idx = np.asarray(calibration, dtype=int)
    y = np.asarray(target_calibration, dtype=np.float64)

    observed = x[:, idx]
    observed_centered = observed - observed.mean(axis=1, keepdims=True)
    target_centered = y - y.mean()
    d_cal = np.mean((observed_centered - target_centered[None, :]) ** 2, axis=1)

    logits = -float(tau) * d_cal - float(beta) * np.asarray(distances, dtype=np.float64)
    logits -= logits.max()
    weights = np.exp(logits)
    weights /= weights.sum()
    return weights @ x


# Patch exactly one pre-score implementation defect. All remaining logic is the
# already frozen V38 implementation.
base.predict_esm_softmax = predict_esm_softmax

# Re-export the names used by focused tests.
v = base.v
v29 = base.v29
build_context_sequences = base.build_context_sequences
cosine_distances = base.cosine_distances
ridge_penalties = base.ridge_penalties
predict_esm_ridge = base.predict_esm_ridge
candidate_family = base.candidate_family


if __name__ == "__main__":
    base.main()
