#!/usr/bin/env python3
"""Probe four concrete correction operators on anonymous categorical fields.

This file evaluates linear-algebra claims, not domain predictions, statistical
benefit, or originality. No model is trained and no saved domain data are read.
"""

import argparse
import json
from pathlib import Path

import numpy as np

from fixed_support_projection import FixedSupportProjection


def incidence(n, edges):
    matrix = np.zeros((len(edges), n))
    for i, (a, b) in enumerate(edges):
        matrix[i, a] = -1
        matrix[i, b] = 1
    return matrix


def pinv(x):
    return np.linalg.pinv(x, rcond=1e-12)


def row_projector(x):
    return pinv(x) @ x


def null_basis(x):
    _, s, vt = np.linalg.svd(x, full_matrices=True)
    rank = int(np.sum(s > 1e-10))
    return vt[rank:].T


def error(x, y=0):
    return float(np.max(np.abs(np.asarray(x) - np.asarray(y))))


def softmax(x):
    ex = np.exp(x - np.max(x, axis=-1, keepdims=True))
    return ex / ex.sum(axis=-1, keepdims=True)


def finite_difference_gradient(matrix, v, labels):
    step = 1e-5
    result = np.zeros_like(v)
    for i in range(len(v)):
        e = np.zeros_like(v)
        e[i] = step
        plus = 0.5 * np.linalg.norm(matrix @ (v + e) - labels) ** 2
        minus = 0.5 * np.linalg.norm(matrix @ (v - e) - labels) ** 2
        result[i] = (plus - minus) / (2 * step)
    return result


def probe_seed(seed):
    rng = np.random.default_rng(seed)
    t, k = 3, 4
    a = np.kron(incidence(t, [(0, 1), (0, 2)]),
                incidence(k, [(0, 1), (0, 2), (0, 3)]))
    n = t * k
    v = rng.normal(size=n)
    observed = rng.normal(size=len(a))
    base_logits = rng.normal(size=k)
    r = row_projector(a)
    u = r @ v
    primary_gradient = a.T @ (a @ v - observed)
    projected_gradient = (a @ r).T @ (a @ r @ v - observed)
    numeric_gradient = finite_difference_gradient(a @ r, v, observed)
    s1 = {
        "projector_idempotence_error": error(r @ r, r),
        "projector_symmetry_error": error(r.T, r),
        "observed_score_error": error(a @ u, a @ v),
        "primary_gradient_error": error(projected_gradient, primary_gradient),
        "finite_difference_gradient_error": error(numeric_gradient, primary_gradient),
        "probability_change": error(softmax(base_logits + v.reshape(t, k)),
                                     softmax(base_logits + u.reshape(t, k))),
        "rank": int(np.linalg.matrix_rank(r)),
    }

    # First context has zero support at every category, fixed before any values.
    mask = np.diag(np.repeat([0.0, 1.0, 1.0], k))
    restricted = a @ mask
    support_block = FixedSupportProjection(a, np.diag(mask))
    r_mask = support_block.projector
    masked = mask @ v
    u_mask = support_block.correct(v)
    centered_masked = r @ masked
    masked_gradient = restricted.T @ (restricted @ v - observed)
    restricted_gradient = (a @ r_mask).T @ (a @ r_mask @ v - observed)
    centering = np.kron(np.eye(t) - np.ones((t, t)) / t,
                        np.eye(k) - np.ones((k, k)) / k)

    # Projecting onto the intersection is a different, more restrictive choice.
    feasible_basis = null_basis(np.vstack([np.eye(n) - r, np.eye(n) - mask]))
    intersection = feasible_basis @ feasible_basis.T
    u_intersection = intersection @ v
    s2 = {
        "restricted_projector_rank": int(np.linalg.matrix_rank(r_mask)),
        "implementation_metadata": support_block.metadata(),
        "independent_pseudoinverse_projector_error": error(
            r_mask, row_projector(restricted)),
        "restricted_idempotence_error": error(r_mask @ r_mask, r_mask),
        "support_zero_error": error((np.eye(n) - mask) @ u_mask),
        "masked_observed_score_error": error(a @ u_mask, a @ masked),
        "masked_primary_gradient_error": error(restricted_gradient, masked_gradient),
        "full_centering_projector_equivalence_error": error(r, centering),
        "centering_breaks_zero_support_magnitude": error(
            (np.eye(n) - mask) @ centered_masked),
        "restricted_versus_centered_observed_error": error(
            a @ u_mask, a @ centered_masked),
        "restricted_versus_centered_probability_change": error(
            softmax(base_logits + u_mask.reshape(t, k)),
            softmax(base_logits + centered_masked.reshape(t, k))),
        "intersection_dimension": feasible_basis.shape[1],
        "intersection_support_error": error((np.eye(n) - mask) @ u_intersection),
        "intersection_centering_error": error((np.eye(n) - r) @ u_intersection),
        "intersection_changes_masked_observed_scores": error(
            a @ u_intersection, a @ masked),
    }

    weights = np.diag(np.linspace(0.1, 10.0, len(a)))
    weighted_projector = row_projector(weights @ a)
    duplicated_projector = row_projector(np.repeat(a, 5, axis=0))
    extra = {
        "positive_row_weight_projector_error": error(weighted_projector, r),
        "fivefold_duplicate_projector_error": error(duplicated_projector, r),
        "all_zero_support_projector_error": error(row_projector(a @ np.zeros((n, n)))),
        "rank_is_sampling_uncertainty": False,
    }

    b = incidence(3, [(0, 1), (1, 2), (2, 0)])
    gradient_projection = b @ pinv(b)
    cycle_projection = np.eye(len(b)) - gradient_projection
    cycle = cycle_projection @ np.ones(len(b))
    scalar_strength = rng.normal(size=3)
    comparisons = b @ scalar_strength
    before = pinv(b) @ comparisons
    after = pinv(b) @ (comparisons + cycle)
    s3 = {
        "cycle_component_norm": float(np.linalg.norm(cycle)),
        "cycle_sum": float(np.sum(cycle)),
        "cycle_node_decoder_error": error(pinv(b) @ cycle),
        "cycle_orthogonality_error": error(b.T @ cycle),
        "cycle_pair_score_change": error(cycle),
        "node_distribution_change_after_cycle_decode": error(
            softmax(before), softmax(after)),
    }

    regularization = 0.5
    gram = a.T @ a
    shrink = np.linalg.solve(gram + regularization * np.eye(n), gram)
    shrunk = shrink @ v
    # Independent spectral calculation of the same ridge minimizer.
    left, singular, right_t = np.linalg.svd(a, full_matrices=False)
    ridge_from_measurements = right_t.T @ (
        (singular / (singular ** 2 + regularization)) * (left.T @ (a @ v)))
    normal_equation_residual = ((gram + regularization * np.eye(n)) @ shrunk -
                                a.T @ (a @ v))
    s4 = {
        "lambda": regularization,
        "ridge_spectral_equivalence_error": error(shrunk, ridge_from_measurements),
        "normal_equation_error": error(normal_equation_residual),
        "observed_score_change": error(a @ shrunk, a @ v),
        "shrinkage_rank": int(np.linalg.matrix_rank(shrink)),
        "unshrunk_row_space_rank": int(np.linalg.matrix_rank(a)),
        "ridge_gradient_stationarity_error": error(
            a.T @ (a @ shrunk - a @ v) + regularization * shrunk),
    }

    exact_checks = [
        s1["projector_idempotence_error"], s1["projector_symmetry_error"],
        s1["observed_score_error"], s1["primary_gradient_error"],
        s2["restricted_idempotence_error"], s2["support_zero_error"],
        s2["independent_pseudoinverse_projector_error"],
        s2["masked_observed_score_error"], s2["masked_primary_gradient_error"],
        s2["full_centering_projector_equivalence_error"],
        s2["restricted_versus_centered_observed_error"],
        s2["intersection_support_error"], s2["intersection_centering_error"],
        extra["positive_row_weight_projector_error"],
        extra["fivefold_duplicate_projector_error"],
        extra["all_zero_support_projector_error"],
        s3["cycle_node_decoder_error"], s3["cycle_orthogonality_error"],
        s3["node_distribution_change_after_cycle_decode"],
        s4["ridge_spectral_equivalence_error"], s4["normal_equation_error"],
        s4["ridge_gradient_stationarity_error"],
    ]
    assert max(exact_checks) < 1e-10
    assert s1["finite_difference_gradient_error"] < 1e-7
    assert s1["probability_change"] > 1e-3
    assert s2["centering_breaks_zero_support_magnitude"] > 1e-3
    assert s2["restricted_versus_centered_probability_change"] > 1e-3
    assert s2["intersection_changes_masked_observed_scores"] > 1e-3
    assert s2["intersection_dimension"] == 3
    assert s2["restricted_projector_rank"] == 6
    assert abs(s3["cycle_component_norm"] - np.sqrt(3)) < 1e-10
    assert s3["cycle_pair_score_change"] > 0.9
    assert s4["observed_score_change"] > 1e-3
    assert s4["shrinkage_rank"] == s4["unshrunk_row_space_rank"] == 6
    return {"seed": seed, "S1": s1, "S2": s2, "S3": s3, "S4": s4,
            "extra": extra, "largest_exact_identity_error": max(exact_checks)}


def implementation_contract_checks():
    a = np.array([[1.0, -1.0, 0.0], [0.0, 1.0, -1.0]])
    block = FixedSupportProjection(a, [1, 0, 1])
    batch = np.array([[0.2, 0.3, 0.4], [1.0, -2.0, 3.0]])
    corrected = block.correct(batch)
    expected_scores = (batch * block.support) @ a.T
    assert error(block.compare(corrected), expected_scores) < 1e-12
    assert error(corrected[:, 1]) < 1e-12
    zero_support = FixedSupportProjection(a, [0, 0, 0])
    assert error(zero_support.correct(batch)) == 0
    no_observations = FixedSupportProjection(np.zeros((0, 3)), [1, 1, 1])
    assert error(no_observations.correct(batch)) == 0
    near_cutoff = FixedSupportProjection(np.diag([1.0, 1e-14, 0.0]), [1, 1, 1])
    cutoff_field = np.ones(3)
    cutoff_score_change = error(near_cutoff.compare(near_cutoff.correct(cutoff_field)),
                               near_cutoff.compare(cutoff_field))
    assert near_cutoff.rank == 1
    assert abs(cutoff_score_change - 1e-14) < 1e-25
    invalid_inputs = [
        lambda: FixedSupportProjection(a, [1, 0.5, 1]),
        lambda: FixedSupportProjection(a, [1, 0]),
        lambda: FixedSupportProjection([[np.nan, 0, 1]], [1, 1, 1]),
        lambda: block.correct([1, 2]),
        lambda: block.correct([np.inf, 0, 0]),
    ]
    for operation in invalid_inputs:
        try:
            operation()
        except ValueError:
            pass
        else:
            raise AssertionError("invalid input accepted")
    return {"batched_supported_score_error": error(block.compare(corrected), expected_scores),
            "zero_support_returns_zero": True, "zero_rows_returns_zero": True,
            "invalid_input_checks": len(invalid_inputs), "dtype": str(corrected.dtype),
            "near_cutoff_rank": near_cutoff.rank,
            "near_cutoff_discarded_score_change": cutoff_score_change,
            "numerical_cutoff_is_exact_observation_preservation": False}


def run():
    return {
        "schema_version": 1,
        "status": "all_anonymous_operator_probes_passed",
        "scope": "linear-algebra witnesses only; no domain data, prediction or fitting",
        "novelty_claim": "none",
        "numpy_version": np.__version__,
        "seed_results": [probe_seed(s) for s in [0, 7, 17, 27, 20261008]],
        "implementation_contract_checks": implementation_contract_checks(),
        "interpretation_limits": [
            "primary-gradient identities exclude changing operators and extra coupled losses",
            "same recorded contrasts do not imply same unobserved outputs",
            "rank and projection do not establish sampling precision or calibration",
            "anonymous operator effects do not establish historical originality or domain benefit",
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    report = run()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"status": report["status"], "seeds": len(report["seed_results"]),
                      "largest_exact_identity_error": max(
                          r["largest_exact_identity_error"] for r in report["seed_results"])}))
