"""Standalone reference implementation of frozen V49 RA-SACT.

This module packages the scientific operators used by the frozen V49 policy without
changing their numerical semantics. In particular, the historical implementation
uses two different calibration distances:

* ACST source matching uses *centered* calibration MSE.
* SACT source weighting uses *raw/uncentered* calibration MSE.

That distinction is intentional here because it is what the archived V25/V36/V49
scorers actually evaluated. Do not silently unify the two distances in a future
cleanup without declaring a new method version.

The module is dataset-agnostic. It contains no outcome files, protein sequences,
or protected-holdout access logic.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Sequence

import numpy as np

ANCHORS = 12
MANTEL_ALPHA = 0.05
MANTEL_PERMUTATIONS = 5_000
MANTEL_SEED = 20261010

ACST_CANDIDATES: tuple[tuple[str, float], ...] = (
    ("CONSENSUS", 0.0),
    ("NEAREST", 1.0),
    ("KNN", 2.0),
    ("KNN", 3.0),
    ("KNN", 5.0),
    ("KNN", 10.0),
    ("SOFTMAX", 0.1),
    ("SOFTMAX", 1.0),
    ("SOFTMAX", 10.0),
    ("SOFTMAX", 100.0),
    ("FULL_RIDGE", 0.01),
    ("FULL_RIDGE", 0.1),
    ("FULL_RIDGE", 1.0),
    ("FULL_RIDGE", 10.0),
    ("FULL_RIDGE", 100.0),
)

SACT_TAUS: tuple[float, ...] = (0.1, 1.0, 10.0, 100.0)
SACT_BETAS: tuple[float, ...] = (0.0, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0)
SACT_CANDIDATES: tuple[tuple[float, float], ...] = tuple(
    (tau, beta) for tau in SACT_TAUS for beta in SACT_BETAS
)


@dataclass(frozen=True)
class SourcePolicy:
    """Source-only state needed to predict one unseen target context."""

    gate: dict
    chosen: dict
    acst_choice: tuple[str, float]
    sact_choice: tuple[float, float]
    acst_ranking: tuple[dict, ...]
    sact_ranking: tuple[dict, ...]
    source_sequences: tuple[str, ...]
    anchors: tuple[int, ...]
    eval_indices: tuple[int, ...]
    source_mean: np.ndarray
    source_residual: np.ndarray


def rankdata(x: Sequence[float] | np.ndarray) -> np.ndarray:
    """Exact tie-aware rank transform used by the archived V24/V49 code."""
    x = np.asarray(x)
    order = np.argsort(x, kind="mergesort")
    ranks = np.empty(len(x), dtype=float)
    i = 0
    while i < len(x):
        q = i + 1
        while q < len(x) and x[order[q]] == x[order[i]]:
            q += 1
        ranks[order[i:q]] = (i + q - 1) / 2 + 1
        i = q
    return ranks


def spearman(a: Sequence[float] | np.ndarray, b: Sequence[float] | np.ndarray) -> float:
    """Exact archived Spearman implementation, including constant-vector behavior."""
    ra, rb = rankdata(a), rankdata(b)
    if ra.std() == 0 or rb.std() == 0:
        return 0.0
    return float(np.corrcoef(ra, rb)[0, 1])


def levenshtein(a: str, b: str) -> int:
    a = str(a).upper()
    b = str(b).upper()
    if len(a) < len(b):
        a, b = b, a
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, start=1):
        cur = [i]
        for j, cb in enumerate(b, start=1):
            cur.append(
                min(
                    cur[-1] + 1,
                    prev[j] + 1,
                    prev[j - 1] + (0 if ca == cb else 1),
                )
            )
        prev = cur
    return int(prev[-1])


def normalized_sequence_distance(a: str, b: str) -> float:
    den = max(len(a), len(b))
    if den == 0:
        return 0.0
    return float(levenshtein(a, b) / den)


def sequence_distance_matrix(sequences: Sequence[str]) -> np.ndarray:
    n = len(sequences)
    out = np.zeros((n, n), dtype=np.float64)
    for i in range(n):
        for j in range(i + 1, n):
            d = normalized_sequence_distance(sequences[i], sequences[j])
            out[i, j] = out[j, i] = d
    return out


def stable_softmax(logits: Sequence[float] | np.ndarray) -> np.ndarray:
    z = np.asarray(logits, dtype=np.float64)
    z = z - np.max(z)
    w = np.exp(z)
    total = float(w.sum())
    if not np.isfinite(total) or total <= 0:
        raise RuntimeError("invalid softmax normalization")
    return w / total


def _validate_profiles(Y: np.ndarray, minimum_contexts: int = 2) -> np.ndarray:
    Y = np.asarray(Y, dtype=np.float64)
    if Y.ndim != 2:
        raise ValueError("profiles must be a two-dimensional context-by-feature matrix")
    if Y.shape[0] < minimum_contexts:
        raise ValueError(f"at least {minimum_contexts} contexts are required")
    if Y.shape[1] <= ANCHORS:
        raise ValueError("number of mutation features must exceed the calibration budget")
    if not np.isfinite(Y).all():
        raise ValueError("profiles contain non-finite values")
    return Y


def build_context(Y: np.ndarray, source_indices: Iterable[int], nanchors: int = ANCHORS) -> dict:
    """Exact source-derived calibration/evaluation split used by V25/V49."""
    Y = _validate_profiles(Y)
    src = np.asarray(list(map(int, source_indices)), dtype=int)
    if len(src) < 1:
        raise ValueError("at least one source context is required")
    mu = np.asarray(Y[src].mean(axis=0), dtype=np.float64)
    residual = np.asarray(Y[src] - mu[None, :], dtype=np.float64)
    variance = residual.var(axis=0)
    order = np.lexsort((np.arange(Y.shape[1]), -variance))
    anchors = tuple(map(int, order[: int(nanchors)]))
    aset = set(anchors)
    eval_idx = np.asarray([q for q in range(Y.shape[1]) if q not in aset], dtype=int)
    return {
        "src": src,
        "mu": mu,
        "residual": residual,
        "variance": variance,
        "anchors": anchors,
        "eval_idx": eval_idx,
    }


def _center(x: Sequence[float] | np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=np.float64)
    return x - x.mean()


def acst_centered_calibration_mse(Y: np.ndarray, target_vector: np.ndarray, ctx: dict) -> np.ndarray:
    """Centered calibration MSE used only by ACST nearest/KNN/softmax matching."""
    a = np.asarray(ctx["anchors"], dtype=int)
    target = _center(np.asarray(target_vector, dtype=np.float64)[a])
    vals = []
    for s in np.asarray(ctx["src"], dtype=int):
        vals.append(float(np.mean((_center(Y[s, a]) - target) ** 2)))
    return np.asarray(vals, dtype=np.float64)


def predict_acst(candidate: tuple[str, float], Y: np.ndarray, target_vector: np.ndarray, ctx: dict) -> np.ndarray:
    """Exact V25 experimental-only predictor."""
    kind, param = candidate
    Y = np.asarray(Y, dtype=np.float64)
    target_vector = np.asarray(target_vector, dtype=np.float64)
    mu = np.asarray(ctx["mu"], dtype=np.float64)
    if kind == "CONSENSUS":
        return mu

    distances = acst_centered_calibration_mse(Y, target_vector, ctx)
    src = np.asarray(ctx["src"], dtype=int)
    if kind == "NEAREST":
        return np.asarray(Y[int(src[int(np.argmin(distances))])], dtype=np.float64)
    if kind == "KNN":
        k = min(int(param), len(src))
        idx = np.argsort(distances, kind="mergesort")[:k]
        return np.asarray(Y[src[idx]].mean(axis=0), dtype=np.float64)
    if kind == "SOFTMAX":
        z = -float(param) * distances
        z = z - z.max()
        w = np.exp(z)
        w = w / w.sum()
        return np.asarray(w @ Y[src], dtype=np.float64)
    if kind == "FULL_RIDGE":
        a = np.asarray(ctx["anchors"], dtype=int)
        R = np.asarray(ctx["residual"], dtype=np.float64)
        X = R[:, a].T
        target = target_vector[a] - mu[a]
        lam = float(param)
        dual = np.linalg.solve(X @ X.T + lam * np.eye(len(a)), target)
        w = X.T @ dual
        return np.asarray(mu + w @ R, dtype=np.float64)
    raise ValueError(f"unknown ACST candidate: {candidate}")


def sact_raw_calibration_mse(Y: np.ndarray, target_vector: np.ndarray, ctx: dict) -> np.ndarray:
    """Raw/uncentered calibration MSE used by frozen V36/V49 SACT weighting."""
    a = np.asarray(ctx["anchors"], dtype=int)
    src = np.asarray(ctx["src"], dtype=int)
    target = np.asarray(target_vector, dtype=np.float64)
    return ((Y[src][:, a] - target[a][None, :]) ** 2).mean(axis=1)


def predict_sact_from_distances(
    candidate: tuple[float, float],
    Y: np.ndarray,
    target_vector: np.ndarray,
    ctx: dict,
    target_to_source_sequence_distance: Sequence[float] | np.ndarray,
) -> np.ndarray:
    """Frozen SACT prediction with raw calibration MSE and sequence distance."""
    tau, beta = map(float, candidate)
    if tau <= 0 or beta < 0:
        raise ValueError("invalid SACT candidate")
    src = np.asarray(ctx["src"], dtype=int)
    d_cal_raw = sact_raw_calibration_mse(Y, target_vector, ctx)
    d_seq = np.asarray(target_to_source_sequence_distance, dtype=np.float64)
    if d_seq.shape != (len(src),):
        raise ValueError("target-to-source sequence distance shape mismatch")
    weights = stable_softmax(-d_cal_raw / tau - beta * d_seq)
    pred = weights @ np.asarray(Y[src], dtype=np.float64)
    if pred.shape != (Y.shape[1],) or not np.isfinite(pred).all():
        raise RuntimeError("invalid SACT prediction")
    return np.asarray(pred, dtype=np.float64)


def predict_sact_archived_signature(
    candidate: tuple[float, float],
    Y: np.ndarray,
    held_index: int,
    ctx: dict,
    seqdist: np.ndarray,
) -> np.ndarray:
    """Compatibility wrapper matching the archived V36 function signature."""
    src = np.asarray(ctx["src"], dtype=int)
    return predict_sact_from_distances(
        candidate,
        np.asarray(Y, dtype=np.float64),
        np.asarray(Y[int(held_index)], dtype=np.float64),
        ctx,
        np.asarray(seqdist[int(held_index), src], dtype=np.float64),
    )


def inner_score_acst(candidate: tuple[str, float], outer_train_indices: Iterable[int], Y: np.ndarray) -> float:
    vals = []
    train = list(map(int, outer_train_indices))
    for held in train:
        src = [i for i in train if i != held]
        ctx = build_context(Y, src)
        pred = predict_acst(candidate, Y, Y[held], ctx)
        vals.append(spearman(Y[held, ctx["eval_idx"]], pred[ctx["eval_idx"]]))
    return float(np.mean(vals))


def choose_acst(train_indices: Iterable[int], Y: np.ndarray) -> tuple[tuple[str, float], list[dict]]:
    train = list(map(int, train_indices))
    scored = [
        (inner_score_acst(candidate, train, Y), order, candidate)
        for order, candidate in enumerate(ACST_CANDIDATES)
    ]
    scored.sort(key=lambda x: (-x[0], x[1]))
    return scored[0][2], [
        {"kind": c[0], "parameter": c[1], "inner_macro_spearman": score}
        for score, _, c in scored
    ]


def inner_score_sact(
    candidate: tuple[float, float],
    outer_train_indices: Iterable[int],
    Y: np.ndarray,
    seqdist: np.ndarray,
) -> float:
    vals = []
    train = list(map(int, outer_train_indices))
    for held in train:
        src = [i for i in train if i != held]
        ctx = build_context(Y, src)
        pred = predict_sact_archived_signature(candidate, Y, held, ctx, seqdist)
        vals.append(spearman(Y[held, ctx["eval_idx"]], pred[ctx["eval_idx"]]))
    return float(np.mean(vals))


def choose_sact(
    train_indices: Iterable[int], Y: np.ndarray, seqdist: np.ndarray
) -> tuple[tuple[float, float], list[dict]]:
    train = list(map(int, train_indices))
    scored = [
        (inner_score_sact(candidate, train, Y, seqdist), order, candidate)
        for order, candidate in enumerate(SACT_CANDIDATES)
    ]
    scored.sort(key=lambda x: (-x[0], x[1]))
    return scored[0][2], [
        {"tau": c[0], "beta": c[1], "inner_macro_spearman": score}
        for score, _, c in scored
    ]


def upper_triangle(distance_matrix: np.ndarray) -> np.ndarray:
    D = np.asarray(distance_matrix, dtype=np.float64)
    if D.ndim != 2 or D.shape[0] != D.shape[1]:
        raise ValueError("distance matrix must be square")
    return D[np.triu_indices(D.shape[0], 1)]


def landscape_distance_matrix(profiles: np.ndarray) -> np.ndarray:
    x = np.asarray(profiles, dtype=np.float64)
    if x.ndim != 2 or x.shape[0] < 3 or not np.isfinite(x).all():
        raise ValueError("invalid source landscape matrix")
    out = np.zeros((x.shape[0], x.shape[0]), dtype=np.float64)
    for i in range(x.shape[0]):
        for j in range(i + 1, x.shape[0]):
            rho = spearman(x[i], x[j])
            if not np.isfinite(rho):
                raise RuntimeError("non-finite source landscape correlation")
            out[i, j] = out[j, i] = 1.0 - rho
    return out


def mantel_regime_gate(
    sequence_distance: np.ndarray,
    source_profiles: np.ndarray,
    seed: int = MANTEL_SEED,
    permutations: int = MANTEL_PERMUTATIONS,
) -> dict:
    D_seq = np.asarray(sequence_distance, dtype=np.float64)
    D_land = landscape_distance_matrix(source_profiles)
    if D_seq.shape != D_land.shape:
        raise ValueError("distance-matrix shape mismatch")
    if not np.allclose(D_seq, D_seq.T, atol=1e-12, rtol=0):
        raise ValueError("sequence-distance matrix is not symmetric")
    x = upper_triangle(D_seq)
    y = upper_triangle(D_land)
    rho = spearman(x, y)
    if not np.isfinite(rho):
        raise RuntimeError("non-finite Mantel statistic")
    rng = np.random.default_rng(int(seed))
    ge = 0
    n = D_seq.shape[0]
    for _ in range(int(permutations)):
        p = rng.permutation(n)
        xp = upper_triangle(D_seq[np.ix_(p, p)])
        rp = spearman(xp, y)
        if not np.isfinite(rp):
            raise RuntimeError("non-finite permuted Mantel statistic")
        ge += int(rp >= rho)
    pvalue = (1.0 + ge) / (float(permutations) + 1.0)
    return {
        "rho": float(rho),
        "p_one_sided": float(pvalue),
        "permutations": int(permutations),
        "eligible": bool(rho > 0.0 and pvalue < MANTEL_ALPHA),
    }


def choose_union(
    gate: dict,
    acst_choice: tuple[str, float],
    acst_ranking: Sequence[dict],
    sact_choice: tuple[float, float],
    sact_ranking: Sequence[dict],
) -> dict:
    a_score = float(acst_ranking[0]["inner_macro_spearman"])
    s_score = float(sact_ranking[0]["inner_macro_spearman"])
    if bool(gate["eligible"]) and s_score > a_score:
        return {
            "family": "SACT",
            "tau": float(sact_choice[0]),
            "beta": float(sact_choice[1]),
            "inner_macro_spearman": s_score,
        }
    return {
        "family": "ACST",
        "kind": str(acst_choice[0]),
        "parameter": float(acst_choice[1]),
        "inner_macro_spearman": a_score,
    }


def fit_source_policy(
    source_profiles: np.ndarray,
    source_sequences: Sequence[str],
    *,
    gate_seed: int = MANTEL_SEED,
    gate_permutations: int = MANTEL_PERMUTATIONS,
) -> SourcePolicy:
    """Fit all training/source-only decisions for one future unseen target.

    No target outcomes or target calibration values are accepted by this function.
    """
    Y = _validate_profiles(source_profiles, minimum_contexts=3)
    if len(source_sequences) != Y.shape[0]:
        raise ValueError("one source sequence is required per source profile")
    seqs = tuple(str(s) for s in source_sequences)
    seqdist = sequence_distance_matrix(seqs)
    train = np.arange(Y.shape[0], dtype=int)
    gate = mantel_regime_gate(seqdist, Y, seed=gate_seed, permutations=gate_permutations)
    acst_choice, acst_rank = choose_acst(train, Y)
    sact_choice, sact_rank = choose_sact(train, Y, seqdist)
    chosen = choose_union(gate, acst_choice, acst_rank, sact_choice, sact_rank)
    ctx = build_context(Y, train)
    return SourcePolicy(
        gate=dict(gate),
        chosen=dict(chosen),
        acst_choice=(str(acst_choice[0]), float(acst_choice[1])),
        sact_choice=(float(sact_choice[0]), float(sact_choice[1])),
        acst_ranking=tuple(dict(x) for x in acst_rank),
        sact_ranking=tuple(dict(x) for x in sact_rank),
        source_sequences=seqs,
        anchors=tuple(int(x) for x in ctx["anchors"]),
        eval_indices=tuple(int(x) for x in ctx["eval_idx"]),
        source_mean=np.asarray(ctx["mu"], dtype=np.float64),
        source_residual=np.asarray(ctx["residual"], dtype=np.float64),
    )


def _policy_context(policy: SourcePolicy, n_sources: int) -> dict:
    return {
        "src": np.arange(n_sources, dtype=int),
        "mu": np.asarray(policy.source_mean, dtype=np.float64),
        "residual": np.asarray(policy.source_residual, dtype=np.float64),
        "anchors": tuple(policy.anchors),
        "eval_idx": np.asarray(policy.eval_indices, dtype=int),
    }


def target_vector_from_calibration(
    n_features: int, anchors: Sequence[int], target_calibration: Sequence[float]
) -> np.ndarray:
    anchors = tuple(map(int, anchors))
    values = np.asarray(target_calibration, dtype=np.float64)
    if values.shape != (len(anchors),):
        raise ValueError("target calibration values must align with the frozen anchor order")
    out = np.zeros(int(n_features), dtype=np.float64)
    out[np.asarray(anchors, dtype=int)] = values
    return out


def predict_unseen_target(
    policy: SourcePolicy,
    source_profiles: np.ndarray,
    target_sequence: str,
    target_calibration: Sequence[float],
) -> np.ndarray:
    """Predict the full target landscape from frozen source-only policy state.

    `target_calibration` must be ordered exactly as `policy.anchors`.
    Evaluation labels are neither accepted nor needed.
    """
    Y = _validate_profiles(source_profiles)
    if Y.shape[0] != len(policy.source_sequences):
        raise ValueError("source profile count changed after policy fitting")
    if Y.shape[1] != len(policy.anchors) + len(policy.eval_indices):
        raise ValueError("source feature count changed after policy fitting")
    ctx = _policy_context(policy, Y.shape[0])
    target = target_vector_from_calibration(Y.shape[1], policy.anchors, target_calibration)

    if policy.chosen["family"] == "ACST":
        return predict_acst(policy.acst_choice, Y, target, ctx)

    if policy.chosen["family"] == "SACT":
        d_seq = np.asarray(
            [normalized_sequence_distance(target_sequence, s) for s in policy.source_sequences],
            dtype=np.float64,
        )
        return predict_sact_from_distances(policy.sact_choice, Y, target, ctx, d_seq)

    raise ValueError(f"unknown chosen family: {policy.chosen}")


__all__ = [
    "ANCHORS",
    "MANTEL_ALPHA",
    "MANTEL_PERMUTATIONS",
    "MANTEL_SEED",
    "ACST_CANDIDATES",
    "SACT_CANDIDATES",
    "SourcePolicy",
    "rankdata",
    "spearman",
    "levenshtein",
    "normalized_sequence_distance",
    "sequence_distance_matrix",
    "stable_softmax",
    "build_context",
    "acst_centered_calibration_mse",
    "predict_acst",
    "sact_raw_calibration_mse",
    "predict_sact_from_distances",
    "predict_sact_archived_signature",
    "inner_score_acst",
    "choose_acst",
    "inner_score_sact",
    "choose_sact",
    "upper_triangle",
    "landscape_distance_matrix",
    "mantel_regime_gate",
    "choose_union",
    "fit_source_policy",
    "target_vector_from_calibration",
    "predict_unseen_target",
]
