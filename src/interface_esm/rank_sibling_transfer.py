"""Standard calibrated weighted-Borda transfer; no new operator novelty.

Only complete source profiles and target calibration values enter prediction.
Rank outputs are dimensionless ordinal utilities, not affinities or assay units.
"""
from __future__ import annotations

import numpy as np
from scipy.stats import rankdata


def percentile_ranks(values):
    """Average-tie midranks along the final axis, scaled into (0, 1)."""
    x = np.asarray(values, dtype=np.float64)
    if x.ndim < 1 or x.shape[-1] < 2 or not np.isfinite(x).all():
        raise ValueError("Require finite rows with at least two entries")
    return (rankdata(x, axis=-1, method="average") - 0.5) / x.shape[-1]


def rank_profiles(sources, groups=None):
    """Rank each source within an explicitly complete partition of its columns."""
    x = np.asarray(sources, dtype=np.float64)
    if x.ndim != 2 or min(x.shape) < 1 or not np.isfinite(x).all():
        raise ValueError("Require finite source-by-mutation matrix")
    if groups is None:
        return percentile_ranks(x)
    out = np.empty_like(x)
    used = []
    for group in groups:
        raw = np.asarray(group)
        if raw.ndim != 1 or raw.dtype.kind not in "iu" or len(raw) < 2:
            raise ValueError("Require integer groups of at least two mutations")
        g = raw.astype(int)
        if np.any(g < 0) or np.any(g >= x.shape[1]):
            raise ValueError("Group index out of range")
        used.extend(g.tolist())
        out[:, g] = percentile_ranks(x[:, g])
    if sorted(used) != list(range(x.shape[1])):
        raise ValueError("Groups must partition every column exactly once")
    return out


def transfer_candidates(sibling_landscapes, calibration_indices,
                        target_calibration, sequence_distances, candidates,
                        *, rank_calibration=True, rank_aggregation=True,
                        groups=None):
    """Predict a batch of frozen (tau, beta) candidates without target queries.

    Raw/raw is the original SACT formula. Rank/rank is calibration-rank
    distance weighting followed by weighted Borda aggregation. The two mixed
    settings are attribution controls, not separately promotable discoveries.
    """
    x = np.asarray(sibling_landscapes, dtype=np.float64)
    raw_idx = np.asarray(calibration_indices)
    y = np.asarray(target_calibration, dtype=np.float64)
    dseq = np.asarray(sequence_distances, dtype=np.float64)
    c = np.asarray(candidates, dtype=np.float64)
    if x.ndim != 2 or x.shape[0] < 1 or x.shape[1] < 2 or not np.isfinite(x).all():
        raise ValueError("Invalid source profiles")
    if raw_idx.ndim != 1 or raw_idx.dtype.kind not in "iu":
        raise ValueError("Calibration indices must be integers")
    idx = raw_idx.astype(int)
    if len(idx) < 2 or len(set(idx.tolist())) != len(idx) or np.any(idx < 0) or np.any(idx >= x.shape[1]):
        raise ValueError("Invalid calibration indices")
    if y.shape != idx.shape or not np.isfinite(y).all():
        raise ValueError("Only finite calibration values of matching length allowed")
    if dseq.shape != (x.shape[0],) or not np.isfinite(dseq).all() or np.any(dseq < 0) or np.any(dseq > 1):
        raise ValueError("Invalid normalized sequence distances")
    if c.ndim != 2 or c.shape[1] != 2 or len(c) == 0 or not np.isfinite(c).all() or np.any(c[:, 0] <= 0) or np.any(c[:, 1] < 0):
        raise ValueError("Require positive tau and nonnegative beta")
    xs, ys = x[:, idx], y
    if rank_calibration:
        xs, ys = percentile_ranks(xs), percentile_ranks(ys)
    distance = np.mean((xs - ys[None, :]) ** 2, axis=1)
    logits = -distance[None, :] / c[:, :1] - c[:, 1:] * dseq[None, :]
    logits -= logits.max(axis=1, keepdims=True)
    weights = np.exp(logits)
    weights /= weights.sum(axis=1, keepdims=True)
    profiles = rank_profiles(x, groups) if rank_aggregation else x
    prediction = weights @ profiles
    if not np.isfinite(prediction).all():
        raise ValueError("Nonfinite prediction")
    return prediction, weights


def transfer_rank_landscape(sibling_landscapes, calibration_indices,
                            target_calibration, sequence_distances,
                            *, tau, beta, groups=None):
    """Calibrated rank/rank operator, with one explicitly frozen setting."""
    p, w = transfer_candidates(sibling_landscapes, calibration_indices,
                               target_calibration, sequence_distances,
                               [(tau, beta)], groups=groups)
    return p[0], w[0]
