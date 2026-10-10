"""V36 raw-calibration sequence-anchored sibling transfer. Novelty claim: none."""
from __future__ import annotations
import numpy as np


def transfer_landscape(sibling_landscapes, calibration_indices, target_calibration,
                       sequence_distances, *, tau: float, beta: float):
    """Return (predicted landscape, source weights), with target support only.

    No held-out query values are accepted. Every source row is a measured sibling
    landscape. Calibration mismatch is raw MSE, exactly as in V36, not centered.
    """
    X=np.asarray(sibling_landscapes,dtype=np.float64)
    raw_indices=np.asarray(calibration_indices)
    if raw_indices.ndim!=1 or not np.issubdtype(raw_indices.dtype,np.integer):
        raise ValueError('Calibration indices must be a vector of integers')
    idx=raw_indices.astype(np.int64)
    y=np.asarray(target_calibration,dtype=np.float64)
    d=np.asarray(sequence_distances,dtype=np.float64)
    tau=float(tau);beta=float(beta)
    if X.ndim!=2 or min(X.shape)<1:raise ValueError('Expected nonempty source matrix')
    if len(idx)<1 or len(set(idx.tolist()))!=len(idx) or np.any(idx<0) or np.any(idx>=X.shape[1]):raise ValueError('Invalid calibration indices')
    if y.shape!=(len(idx),) or d.shape!=(X.shape[0],):raise ValueError('Support/distance geometry mismatch')
    if not(np.isfinite(X).all() and np.isfinite(y).all() and np.isfinite(d).all()):raise ValueError('Nonfinite inputs')
    if np.any(d<0) or np.any(d>1) or not np.isfinite(tau) or not np.isfinite(beta) or tau<=0 or beta<0:raise ValueError('Invalid distance/tau/beta')
    mse=((X[:,idx]-y[None,:])**2).mean(axis=1)
    z=-mse/tau-beta*d
    if not np.isfinite(z).all():raise ValueError('Nonfinite logits')
    z-=z.max();w=np.exp(z);w/=w.sum()
    return np.asarray(w@X,dtype=np.float64),w
