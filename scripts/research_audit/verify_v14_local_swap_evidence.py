#!/usr/bin/env python3
from __future__ import annotations

import argparse
import itertools
import json
import math
from pathlib import Path

import numpy as np


def logmeanexp(x: np.ndarray, axis: int = -1) -> np.ndarray:
    m = np.max(x, axis=axis, keepdims=True)
    return np.log(np.mean(np.exp(x - m), axis=axis)) + np.squeeze(m, axis=axis)


def softmax(x: np.ndarray) -> np.ndarray:
    z = x - np.max(x)
    e = np.exp(z)
    return e / e.sum()


def swap_scores_fast(pair: np.ndarray) -> tuple[np.ndarray, list[tuple[int, int]]]:
    """Return [AA,K] scores for identity plus every transposition.

    pair has shape [AA,M,M], rows=target feature, columns=geometry slot.
    """
    aa, m, m2 = pair.shape
    if m != m2:
        raise ValueError("pair matrix must be square")
    idx = np.arange(m)
    s0 = pair[:, idx, idx].mean(axis=1)
    scores = [s0]
    swaps: list[tuple[int, int]] = []
    for j in range(m):
        for k in range(j + 1, m):
            delta = (pair[:, j, k] + pair[:, k, j] - pair[:, j, j] - pair[:, k, k]) / m
            scores.append(s0 + delta)
            swaps.append((j, k))
    return np.stack(scores, axis=1), swaps


def explicit_swap_score(pair: np.ndarray, j: int, k: int) -> np.ndarray:
    aa, m, _ = pair.shape
    p = np.arange(m)
    p[j], p[k] = p[k], p[j]
    cols = np.arange(m)
    return pair[:, p, cols].mean(axis=1)


def evidence(pair: np.ndarray) -> np.ndarray:
    scores, _ = swap_scores_fast(pair)
    return scores[:, 0] - logmeanexp(scores, axis=1)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", required=True)
    ap.add_argument("--seed", type=int, default=41)
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    aa, m = 20, 7
    pair = rng.normal(size=(aa, m, m))
    scores, swaps = swap_scores_fast(pair)

    explicit_errors = []
    for column, (j, k) in enumerate(swaps, start=1):
        explicit_errors.append(float(np.max(np.abs(scores[:, column] - explicit_swap_score(pair, j, k)))))
    fast_error = max(explicit_errors) if explicit_errors else 0.0

    # Additive candidate-specific target and geometry terms must cancel.
    target_main = rng.normal(size=(aa, m, 1))
    geometry_main = rng.normal(size=(aa, 1, m))
    candidate_const = rng.normal(size=(aa, 1, 1))
    additive = target_main + geometry_main + candidate_const
    additive_evidence = evidence(additive)

    # Candidate-specific common shift across all pair entries must cancel.
    shift = rng.normal(size=(aa, 1, 1))
    e0 = evidence(pair)
    shifted = evidence(pair + shift)
    shift_error = float(np.max(np.abs(e0 - shifted)))

    # Joint relabeling of target and geometry indices must leave the set invariant.
    order = rng.permutation(m)
    relabeled = pair[:, order][:, :, order]
    relabel_error = float(np.max(np.abs(e0 - evidence(relabeled))))

    # Final categorical distribution is well defined.
    p0 = softmax(rng.normal(size=aa))
    p = softmax(np.log(p0) + e0)

    # Explicit cycle-only boundary witness. Every transposition has zero score
    # relative to identity, but a 3-cycle has nonzero assignment score.
    cycle = np.zeros((1, 3, 3), dtype=np.float64)
    cycle[0] = np.array([[0.0, 1.0, -1.0],
                         [-1.0, 0.0, 1.0],
                         [1.0, -1.0, 0.0]])
    cycle_local = float(evidence(cycle)[0])
    cols3 = np.arange(3)
    p_cycle = np.array([2, 0, 1])
    cycle_global_score = float(cycle[:, p_cycle, cols3].mean(axis=1)[0])
    identity_score = float(cycle[:, cols3, cols3].mean(axis=1)[0])

    k_null = 1 + m * (m - 1) // 2
    max_evidence = float(np.max(e0))
    upper_margin = float(math.log(k_null) - max_evidence)

    assertions = {
        "fast_swap_delta_matches_explicit_assignments": fast_error < 1e-12,
        "additive_target_geometry_main_effects_cancel": float(np.max(np.abs(additive_evidence))) < 1e-12,
        "candidate_common_shift_cancels": shift_error < 1e-12,
        "joint_relabeling_invariant": relabel_error < 1e-12,
        "null_size_is_quadratic": k_null == 1 + len(swaps),
        "identity_included_upper_bound_holds": upper_margin >= -1e-12,
        "final_distribution_normalized": abs(float(p.sum()) - 1.0) < 1e-12,
        "final_distribution_positive": bool(np.all(p > 0)),
        "cycle_witness_local_evidence_zero": abs(cycle_local) < 1e-12,
        "cycle_witness_global_assignment_changes": abs(cycle_global_score - identity_score) > 0.5,
    }

    report = {
        "schema_version": 1,
        "seed": args.seed,
        "novelty_claim": "NONE",
        "biological_model_fit": False,
        "architecture": "candidate-aware complete single-transposition registration likelihood ratio",
        "all_assertions_pass": all(assertions.values()),
        "assertions": assertions,
        "checks": {
            "m": m,
            "amino_acids": aa,
            "local_null_registrations": k_null,
            "full_permutation_registrations": math.factorial(m),
            "max_fast_vs_explicit_swap_error": fast_error,
            "max_additive_evidence_abs": float(np.max(np.abs(additive_evidence))),
            "candidate_shift_invariance_max_abs": shift_error,
            "joint_relabeling_max_abs": relabel_error,
            "max_evidence": max_evidence,
            "log_local_null_size": float(math.log(k_null)),
            "upper_bound_margin": upper_margin,
            "final_probability_sum": float(p.sum()),
            "cycle_local_evidence": cycle_local,
            "cycle_identity_score": identity_score,
            "cycle_global_three_cycle_score": cycle_global_score,
        },
        "interpretation": [
            "V14 preserves target-feature and geometry-slot multiplicities exactly in every one-swap counterfactual.",
            "All one-swap scores are computable from the pair matrix in quadratic time after shared pair scoring.",
            "The cycle witness proves V14 is deliberately local registration evidence, not the full permutation partition.",
            "No biological usefulness or historical novelty is established by this verifier."
        ],
    }

    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps(report, indent=2, sort_keys=True))
    if not report["all_assertions_pass"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
