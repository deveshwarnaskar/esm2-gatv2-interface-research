"""Adaptive Calibrated Sibling Transfer (ACST).

A lightweight cross-assay adaptation component for mutation-effect landscapes.
It transfers measured sibling-context landscapes to a new context using a small
calibration set.  Model/hyperparameter selection is intentionally external so
research protocols can keep train/validation splits explicit and auditable.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Sequence

import numpy as np


@dataclass(frozen=True)
class TransferExpert:
    kind: str
    parameter: float = 0.0


def _as_profiles(source_profiles: np.ndarray) -> np.ndarray:
    x = np.asarray(source_profiles, dtype=np.float64)
    if x.ndim != 2 or x.shape[0] < 2 or x.shape[1] < 1:
        raise ValueError("source_profiles must be [n_siblings, n_features]")
    if not np.isfinite(x).all():
        raise ValueError("source_profiles contains non-finite values")
    return x


def _center(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=np.float64)
    return x - x.mean()


def rank_probe_groups(
    source_profiles: np.ndarray,
    groups: Sequence[Sequence[int]],
) -> tuple[int, ...]:
    """Rank candidate calibration groups by sibling-context variance.

    The score for a group is the mean feature-wise variance across sibling
    contexts.  Ties are resolved by original group index, making the ranking
    deterministic and outcome-independent for a held-out target.
    """
    x = _as_profiles(source_profiles)
    scores: list[float] = []
    for group in groups:
        idx = np.asarray(list(group), dtype=int)
        if idx.size == 0 or idx.min() < 0 or idx.max() >= x.shape[1]:
            raise ValueError("invalid probe group")
        scores.append(float(np.var(x[:, idx], axis=0).mean()))
    return tuple(sorted(range(len(groups)), key=lambda i: (-scores[i], i)))


def calibration_feature_indices(
    groups: Sequence[Sequence[int]],
    ranked_group_indices: Sequence[int],
    budget_groups: int,
) -> np.ndarray:
    if budget_groups < 1 or budget_groups > len(ranked_group_indices):
        raise ValueError("budget_groups outside ranked probe range")
    idx = [int(j) for gi in ranked_group_indices[:budget_groups] for j in groups[int(gi)]]
    out = np.asarray(idx, dtype=int)
    if len(np.unique(out)) != len(out):
        raise ValueError("calibration groups overlap")
    return out


def centered_calibration_mse(
    source_profiles: np.ndarray,
    target_calibration: np.ndarray,
    calibration_indices: Iterable[int],
) -> np.ndarray:
    x = _as_profiles(source_profiles)
    idx = np.asarray(list(calibration_indices), dtype=int)
    y = np.asarray(target_calibration, dtype=np.float64)
    if y.shape != (len(idx),):
        raise ValueError("target_calibration length mismatch")
    if idx.size == 0 or idx.min() < 0 or idx.max() >= x.shape[1]:
        raise ValueError("invalid calibration indices")
    yc = _center(y)
    return np.asarray([np.mean((_center(row[idx]) - yc) ** 2) for row in x], dtype=np.float64)


def predict_profile(
    source_profiles: np.ndarray,
    target_calibration: np.ndarray,
    calibration_indices: Iterable[int],
    expert: TransferExpert,
) -> np.ndarray:
    """Predict the full target landscape using one ACST transfer expert."""
    x = _as_profiles(source_profiles)
    idx = np.asarray(list(calibration_indices), dtype=int)
    y = np.asarray(target_calibration, dtype=np.float64)
    mu = x.mean(axis=0)
    kind = expert.kind.upper()

    if kind == "CONSENSUS":
        return mu.copy()

    d = centered_calibration_mse(x, y, idx)
    if kind == "NEAREST":
        return x[int(np.argmin(d))].copy()

    if kind == "KNN":
        k = min(max(1, int(round(expert.parameter))), x.shape[0])
        nearest = np.argsort(d, kind="mergesort")[:k]
        return x[nearest].mean(axis=0)

    if kind == "SOFTMAX":
        tau = float(expert.parameter)
        if tau < 0:
            raise ValueError("softmax temperature multiplier must be non-negative")
        z = -tau * d
        z -= z.max()
        w = np.exp(z)
        w /= w.sum()
        return w @ x

    if kind == "FULL_RIDGE":
        lam = float(expert.parameter)
        if lam <= 0:
            raise ValueError("ridge lambda must be positive")
        residual = x - mu[None, :]
        design = residual[:, idx].T
        target_residual = y - mu[idx]
        gram = design.T @ design + lam * np.eye(design.shape[1])
        weights = np.linalg.solve(gram, design.T @ target_residual)
        return mu + weights @ residual

    raise ValueError(f"unknown ACST expert kind: {expert.kind}")


def default_experts() -> tuple[TransferExpert, ...]:
    """Expert family used in the V25/V26 matched-access challenges."""
    experts = [TransferExpert("CONSENSUS"), TransferExpert("NEAREST", 1.0)]
    experts += [TransferExpert("KNN", float(k)) for k in (2, 3, 5, 10)]
    experts += [TransferExpert("SOFTMAX", float(t)) for t in (0.1, 1.0, 10.0, 100.0)]
    experts += [TransferExpert("FULL_RIDGE", float(l)) for l in (0.01, 0.1, 1.0, 10.0, 100.0)]
    return tuple(experts)
