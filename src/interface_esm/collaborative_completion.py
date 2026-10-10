"""Standard truncated-SVD collaborative-filtering fold-in (no new operator)."""
from __future__ import annotations

import numpy as np


def fit_source_factors(source_profiles: np.ndarray, rank: int = 0):
    """Factor sibling-centered matrix R as U Z; rank=0 retains its full span."""
    x = np.asarray(source_profiles, dtype=np.float64)
    if x.ndim != 2 or min(x.shape) < 1 or not np.isfinite(x).all():
        raise ValueError("finite two-dimensional source profiles required")
    if rank < 0:
        raise ValueError("rank must be nonnegative")
    mu = x.mean(axis=0)
    residual = x - mu
    # Left singular vectors from a small sibling Gram matrix; Z = Sigma V.T.
    values, vectors = np.linalg.eigh(residual @ residual.T)
    order = np.argsort(-values, kind="stable")
    tolerance = max(float(values.max()), 1.0) * 1e-12
    available = int(np.count_nonzero(values > tolerance))
    take = available if rank == 0 else min(int(rank), available)
    u = vectors[:, order[:take]]
    return mu, u.T @ residual


def fold_in_profile(mu, factors, calibration_indices, target_calibration, penalty):
    """Fit target latent coordinates on observed items, then fill all items."""
    mu = np.asarray(mu, dtype=np.float64)
    z = np.asarray(factors, dtype=np.float64)
    idx = np.asarray(calibration_indices, dtype=int)
    y = np.asarray(target_calibration, dtype=np.float64)
    if (mu.ndim != 1 or z.ndim != 2 or z.shape[1] != len(mu)
            or idx.ndim != 1 or idx.size == 0 or idx.min() < 0
            or idx.max() >= len(mu) or len(np.unique(idx)) != len(idx)
            or y.shape != idx.shape or not np.isfinite(y).all()
            or not np.isfinite(mu).all() or not np.isfinite(z).all()
            or not np.isfinite(penalty) or penalty <= 0):
        raise ValueError("invalid fold-in inputs")
    design = z[:, idx].T
    coordinate = np.linalg.solve(
        design.T @ design + penalty * np.eye(z.shape[0]),
        design.T @ (y - mu[idx]),
    )
    return mu + coordinate @ z
