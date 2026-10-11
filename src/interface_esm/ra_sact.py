"""Auditable reference operators for V49 RA-SACT.

This module deliberately separates the paper-facing prospective SACT operator
from two historical development operators that are required for exact
reproduction of archived JUN and SH3 experiments.

It does *not* retune V49, choose new calibration budgets, or inspect protected
holdouts. System-specific fold construction and candidate selection remain
protocol concerns; the functions here make the transfer operators and the
conservative family decision explicit and testable.
"""
from __future__ import annotations

from dataclasses import dataclass
from enum import Enum
from typing import Iterable, Sequence

import numpy as np


class SACTMode(str, Enum):
    """Frozen SACT operator variants that must not be conflated."""

    CANONICAL_CENTERED_DIVISOR = "canonical_centered_divisor"
    HISTORICAL_JUN_RAW_DIVISOR = "historical_jun_raw_divisor"
    HISTORICAL_SH3_CENTERED_MULTIPLIER = "historical_sh3_centered_multiplier"


@dataclass(frozen=True)
class SACTCandidate:
    """One frozen SACT grid point.

    ``scale`` is called ``tau`` in the V49 prose/canonical and JUN historical
    divisor forms. In historical SH3/V37 it is the first grid coordinate and
    acts as a calibration multiplier (``kappa``). Keeping one neutral field
    name avoids pretending those historical parameterizations are identical.
    """

    scale: float
    beta: float

    def validate(self) -> None:
        if not np.isfinite(self.scale) or self.scale <= 0:
            raise ValueError("SACT calibration scale must be finite and positive")
        if not np.isfinite(self.beta) or self.beta < 0:
            raise ValueError("SACT beta must be finite and non-negative")


DEFAULT_SACT_GRID: tuple[SACTCandidate, ...] = tuple(
    SACTCandidate(float(scale), float(beta))
    for scale in (0.1, 1.0, 10.0, 100.0)
    for beta in (0.0, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0)
)


@dataclass(frozen=True)
class RegimeGateResult:
    rho: float
    p_one_sided: float
    permutations: int
    eligible: bool


@dataclass(frozen=True)
class FamilyDecision:
    selected_family: str
    gate_eligible: bool
    acst_inner_score: float
    sact_inner_score: float


def _as_profiles(source_profiles: np.ndarray) -> np.ndarray:
    x = np.asarray(source_profiles, dtype=np.float64)
    if x.ndim != 2 or x.shape[0] < 1 or x.shape[1] < 1:
        raise ValueError("source_profiles must be [n_sources, n_features]")
    if not np.isfinite(x).all():
        raise ValueError("source_profiles contains non-finite values")
    return x


def _as_indices(indices: Iterable[int], n_features: int) -> np.ndarray:
    idx = np.asarray(list(indices), dtype=int)
    if idx.ndim != 1 or idx.size < 1:
        raise ValueError("calibration_indices must be a non-empty 1D sequence")
    if idx.min() < 0 or idx.max() >= n_features:
        raise ValueError("calibration index outside feature range")
    if len(np.unique(idx)) != len(idx):
        raise ValueError("calibration_indices contains duplicates")
    return idx


def stable_softmax(logits: np.ndarray) -> np.ndarray:
    z = np.asarray(logits, dtype=np.float64)
    if z.ndim != 1 or z.size < 1 or not np.isfinite(z).all():
        raise ValueError("logits must be a finite non-empty vector")
    z = z - np.max(z)
    w = np.exp(z)
    total = float(w.sum())
    if not np.isfinite(total) or total <= 0:
        raise RuntimeError("invalid SACT softmax normalization")
    return w / total


def raw_calibration_mse(
    source_profiles: np.ndarray,
    target_calibration: np.ndarray,
    calibration_indices: Iterable[int],
) -> np.ndarray:
    """Historical JUN/V36 raw support MSE."""
    x = _as_profiles(source_profiles)
    idx = _as_indices(calibration_indices, x.shape[1])
    y = np.asarray(target_calibration, dtype=np.float64)
    if y.shape != (idx.size,) or not np.isfinite(y).all():
        raise ValueError("target_calibration does not match calibration_indices")
    return np.mean((x[:, idx] - y[None, :]) ** 2, axis=1, dtype=np.float64)


def centered_calibration_mse(
    source_profiles: np.ndarray,
    target_calibration: np.ndarray,
    calibration_indices: Iterable[int],
) -> np.ndarray:
    """V25/V26 and paper-facing centered calibration MSE.

    The per-source loop is intentional. It preserves the exact floating-point
    reduction order of the archived V25/V26 helper instead of replacing it with
    an algebraically equivalent vectorized reduction that can differ by a few
    low-order bits.
    """
    x = _as_profiles(source_profiles)
    idx = _as_indices(calibration_indices, x.shape[1])
    y = np.asarray(target_calibration, dtype=np.float64)
    if y.shape != (idx.size,) or not np.isfinite(y).all():
        raise ValueError("target_calibration does not match calibration_indices")
    target_centered = y - y.mean()
    return np.asarray(
        [
            np.mean(((row[idx] - row[idx].mean()) - target_centered) ** 2)
            for row in x
        ],
        dtype=np.float64,
    )


def sact_source_weights(
    source_profiles: np.ndarray,
    target_calibration: np.ndarray,
    calibration_indices: Iterable[int],
    target_to_source_sequence_distances: Sequence[float],
    candidate: SACTCandidate,
    *,
    mode: SACTMode = SACTMode.CANONICAL_CENTERED_DIVISOR,
) -> np.ndarray:
    """Return source weights for one explicitly named SACT operator mode."""
    candidate.validate()
    x = _as_profiles(source_profiles)
    idx = _as_indices(calibration_indices, x.shape[1])
    dseq = np.asarray(target_to_source_sequence_distances, dtype=np.float64)
    if dseq.shape != (x.shape[0],) or not np.isfinite(dseq).all():
        raise ValueError("sequence distances must have one finite value per source")
    if np.any(dseq < 0):
        raise ValueError("sequence distances must be non-negative")

    if mode == SACTMode.HISTORICAL_JUN_RAW_DIVISOR:
        dcal = raw_calibration_mse(x, target_calibration, idx)
        logits = -dcal / candidate.scale - candidate.beta * dseq
    elif mode == SACTMode.HISTORICAL_SH3_CENTERED_MULTIPLIER:
        dcal = centered_calibration_mse(x, target_calibration, idx)
        logits = -candidate.scale * dcal - candidate.beta * dseq
    elif mode == SACTMode.CANONICAL_CENTERED_DIVISOR:
        dcal = centered_calibration_mse(x, target_calibration, idx)
        logits = -dcal / candidate.scale - candidate.beta * dseq
    else:  # pragma: no cover - Enum normally prevents this
        raise ValueError(f"unsupported SACT mode: {mode}")

    return stable_softmax(logits)


def predict_sact(
    source_profiles: np.ndarray,
    target_calibration: np.ndarray,
    calibration_indices: Iterable[int],
    target_to_source_sequence_distances: Sequence[float],
    candidate: SACTCandidate,
    *,
    mode: SACTMode = SACTMode.CANONICAL_CENTERED_DIVISOR,
) -> np.ndarray:
    """Predict a full target profile with one frozen SACT candidate."""
    x = _as_profiles(source_profiles)
    w = sact_source_weights(
        x,
        target_calibration,
        calibration_indices,
        target_to_source_sequence_distances,
        candidate,
        mode=mode,
    )
    pred = w @ x
    if pred.shape != (x.shape[1],) or not np.isfinite(pred).all():
        raise RuntimeError("invalid SACT prediction")
    return np.asarray(pred, dtype=np.float64)


def choose_family(
    *,
    gate_eligible: bool,
    acst_inner_score: float,
    sact_inner_score: float,
) -> FamilyDecision:
    """Apply the frozen conservative RA-SACT family rule.

    SACT is admitted only when the source-only gate is eligible *and* its best
    source-only inner score is strictly greater than the matched ACST score.
    Exact ties return ACST.
    """
    ac = float(acst_inner_score)
    sa = float(sact_inner_score)
    if not np.isfinite(ac) or not np.isfinite(sa):
        raise ValueError("inner scores must be finite")
    selected = "SACT" if bool(gate_eligible) and sa > ac else "ACST"
    return FamilyDecision(
        selected_family=selected,
        gate_eligible=bool(gate_eligible),
        acst_inner_score=ac,
        sact_inner_score=sa,
    )


def apply_family_decision(
    acst_prediction: np.ndarray,
    sact_prediction: np.ndarray,
    decision: FamilyDecision,
) -> np.ndarray:
    """Return the selected prediction, preserving exact ACST fallback."""
    ac = np.asarray(acst_prediction, dtype=np.float64)
    sa = np.asarray(sact_prediction, dtype=np.float64)
    if ac.shape != sa.shape or ac.ndim != 1:
        raise ValueError("ACST and SACT predictions must be same-shape vectors")
    if not np.isfinite(ac).all() or not np.isfinite(sa).all():
        raise ValueError("predictions must be finite")
    if decision.selected_family == "SACT":
        return sa.copy()
    if decision.selected_family == "ACST":
        # Exact fallback semantics: do not blend, renormalize, or recompute.
        return ac.copy()
    raise ValueError(f"unknown selected family: {decision.selected_family}")


def levenshtein(a: str, b: str) -> int:
    """Unit-cost Levenshtein distance used by the historical SACT scripts."""
    aa = str(a).upper()
    bb = str(b).upper()
    if len(aa) < len(bb):
        aa, bb = bb, aa
    prev = list(range(len(bb) + 1))
    for i, ca in enumerate(aa, start=1):
        cur = [i]
        for j, cb in enumerate(bb, start=1):
            cur.append(min(cur[-1] + 1, prev[j] + 1, prev[j - 1] + (0 if ca == cb else 1)))
        prev = cur
    return int(prev[-1])


def normalized_sequence_distance(a: str, b: str) -> float:
    den = max(len(str(a)), len(str(b)))
    if den == 0:
        return 0.0
    return float(levenshtein(a, b) / den)


def sequence_distance_matrix(sequences: Sequence[str]) -> np.ndarray:
    seqs = [str(s) for s in sequences]
    n = len(seqs)
    if n < 2:
        raise ValueError("at least two source sequences are required")
    out = np.zeros((n, n), dtype=np.float64)
    for i in range(n):
        for j in range(i + 1, n):
            out[i, j] = out[j, i] = normalized_sequence_distance(seqs[i], seqs[j])
    return out


def _average_ranks(values: np.ndarray) -> np.ndarray:
    """Average ranks with deterministic tie handling, 0-based rank values."""
    x = np.asarray(values, dtype=np.float64)
    if x.ndim != 1 or not np.isfinite(x).all():
        raise ValueError("rank input must be a finite vector")
    order = np.argsort(x, kind="mergesort")
    ranks = np.empty(len(x), dtype=np.float64)
    i = 0
    while i < len(x):
        j = i + 1
        while j < len(x) and x[order[j]] == x[order[i]]:
            j += 1
        mean_rank = 0.5 * (i + j - 1)
        ranks[order[i:j]] = mean_rank
        i = j
    return ranks


def spearman(a: Sequence[float], b: Sequence[float]) -> float:
    x = np.asarray(a, dtype=np.float64)
    y = np.asarray(b, dtype=np.float64)
    if x.shape != y.shape or x.ndim != 1 or x.size < 2:
        raise ValueError("Spearman inputs must be same-shape vectors with >=2 values")
    rx = _average_ranks(x)
    ry = _average_ranks(y)
    rx -= rx.mean()
    ry -= ry.mean()
    den = float(np.sqrt(np.dot(rx, rx) * np.dot(ry, ry)))
    if den == 0:
        return 0.0
    return float(np.dot(rx, ry) / den)


def landscape_distance_matrix(source_profiles: np.ndarray) -> np.ndarray:
    x = _as_profiles(source_profiles)
    if x.shape[0] < 3:
        raise ValueError("at least three source contexts are required for a regime gate")
    out = np.zeros((x.shape[0], x.shape[0]), dtype=np.float64)
    for i in range(x.shape[0]):
        for j in range(i + 1, x.shape[0]):
            d = 1.0 - spearman(x[i], x[j])
            out[i, j] = out[j, i] = d
    return out


def mantel_regime_gate(
    source_sequences: Sequence[str],
    source_profiles: np.ndarray,
    *,
    permutations: int = 5000,
    alpha: float = 0.05,
    seed: int = 20261010,
) -> RegimeGateResult:
    """Source-only one-sided Mantel gate used by V49.

    The sequence-distance labels are jointly permuted while the landscape
    distances remain fixed. The +1 numerator/denominator correction matches the
    frozen V49 implementation.
    """
    if permutations < 1:
        raise ValueError("permutations must be positive")
    if not (0.0 < alpha < 1.0):
        raise ValueError("alpha must lie in (0,1)")
    dseq = sequence_distance_matrix(source_sequences)
    dland = landscape_distance_matrix(source_profiles)
    if dseq.shape != dland.shape:
        raise ValueError("source sequence/profile count mismatch")
    tri = np.triu_indices(len(dseq), 1)
    x = dseq[tri]
    y = dland[tri]
    rho = spearman(x, y)
    rng = np.random.default_rng(int(seed))
    ge = 0
    for _ in range(int(permutations)):
        p = rng.permutation(len(dseq))
        rp = spearman(dseq[np.ix_(p, p)][tri], y)
        ge += int(rp >= rho)
    p_one = float((1 + ge) / (int(permutations) + 1))
    return RegimeGateResult(
        rho=float(rho),
        p_one_sided=p_one,
        permutations=int(permutations),
        eligible=bool(rho > 0 and p_one < alpha),
    )
