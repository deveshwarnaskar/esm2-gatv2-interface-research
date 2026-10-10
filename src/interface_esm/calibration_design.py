"""Standard source-only D-optimal measurement selection; no operator novelty."""
from __future__ import annotations

import numpy as np


def _validate(sources, pool, budget):
    x = np.asarray(sources, dtype=float)
    p = np.asarray(pool)
    if x.ndim != 2 or min(x.shape) < 1 or not np.isfinite(x).all():
        raise ValueError("Require finite source landscapes")
    if p.ndim != 1 or p.dtype.kind not in "iu" or len(p) == 0:
        raise ValueError("Require integer candidate indices")
    p = p.astype(int)
    if len(set(p.tolist())) != len(p) or np.any(p < 0) or np.any(p >= x.shape[1]):
        raise ValueError("Invalid candidate pool")
    if isinstance(budget, bool) or not isinstance(budget, (int, np.integer)) or not 1 <= budget <= len(p):
        raise ValueError("Invalid measurement budget")
    return x, p


def d_optimal_support(sibling_landscapes, candidate_indices, budget=19):
    """Greedy logdet(I + sum v v^T), with globally scaled source residuals.

    Only source outcomes enter selection. Ties use ascending mutation index.
    All-zero residuals use ascending indices (deterministic zero-information
    fallback). The fixed identity regularizer is not fitted to target data.
    """
    x, pool = _validate(sibling_landscapes, candidate_indices, budget)
    pool = np.sort(pool)
    r = x[:, pool] - x[:, pool].mean(axis=0, keepdims=True)
    scale = np.sqrt(np.mean(np.sum(r * r, axis=0)))
    if not np.isfinite(scale):
        raise ValueError("Nonfinite information scale")
    if scale == 0:
        return pool[:budget].copy()
    v = r / scale
    inv = np.eye(x.shape[0])
    available = np.ones(len(pool), dtype=bool)
    chosen = []
    for _ in range(budget):
        gain = np.log1p(np.maximum(np.sum(v * (inv @ v), axis=0), 0))
        gain[~available] = -np.inf
        k = int(np.argmax(gain))
        chosen.append(int(pool[k]))
        z = inv @ v[:, k]
        inv -= np.outer(z, z) / (1 + v[:, k] @ z)
        inv = (inv + inv.T) / 2
        available[k] = False
    return np.asarray(chosen, dtype=int)


def spread_support(sibling_landscapes, anchor_groups, budget=19):
    """Source-variance ordered mutations, round-robin over ordered anchors."""
    groups = [np.asarray(g) for g in anchor_groups]
    if not groups or any(g.ndim != 1 or g.dtype.kind not in "iu" or len(g) == 0 for g in groups):
        raise ValueError("Require nonempty integer anchor groups")
    x, _ = _validate(sibling_landscapes, np.concatenate(groups), budget)
    var = np.var(x, axis=0)
    queues = [g[np.lexsort((g, -var[g]))].tolist() for g in groups]
    chosen = []
    while len(chosen) < budget:
        for queue in queues:
            if queue:
                chosen.append(queue.pop(0))
            if len(chosen) == budget:
                break
    return np.asarray(chosen, dtype=int)
