"""Independent anonymous-array audit of a local assignment score operator.

This checks generic mathematics only. It does not execute the production model,
fit a model, acquire datasets, generate sequences or make domain predictions.
"""

import argparse
import itertools
import json
import math
from pathlib import Path

import numpy as np


def logsumexp(x, axis=0):
    maximum = np.max(x, axis=axis)
    return maximum + np.log(np.exp(x - np.expand_dims(maximum, axis)).sum(axis=axis))


def local_scores(pair):
    m = pair.shape[0]
    identity = pair[np.arange(m), np.arange(m)].mean(axis=0)
    scores = [identity]
    for j in range(m):
        for k in range(j + 1, m):
            delta = (pair[j, k] + pair[k, j] - pair[j, j] - pair[k, k]) / m
            scores.append(identity + delta)
    return np.asarray(scores)


def evidence(pair):
    scores = local_scores(pair)
    return scores[0] - logsumexp(scores) + math.log(len(scores))


def explicit_scores(pair):
    m = pair.shape[0]
    registrations = [np.arange(m)]
    for j in range(m):
        for k in range(j + 1, m):
            p = np.arange(m)
            p[j], p[k] = p[k], p[j]
            registrations.append(p)
    return np.asarray([pair[p, np.arange(m)].mean(axis=0) for p in registrations])


def swap_deltas(matrix):
    m = len(matrix)
    return np.array([(matrix[j, k] + matrix[k, j] - matrix[j, j] - matrix[k, k]) / m
                     for j in range(m) for k in range(j + 1, m)])


def probe():
    checks = []
    for seed in (0, 7, 17, 37, 20261008):
        rng = np.random.default_rng(seed)
        for m in range(2, 8):
            pair = rng.normal(size=(m, m, 4))
            fast = local_scores(pair)
            direct = explicit_scores(pair)
            centered_form = -logsumexp(fast - fast[0]) + math.log(len(fast))
            ce_form = math.log(len(fast)) + fast[0] - logsumexp(fast)
            # Every antisymmetric table has zero diagonal and cancels in swap deltas.
            random = rng.normal(size=pair.shape)
            antisymmetric = random - random.transpose(1, 0, 2)
            permutation = rng.permutation(m)
            errors = {
                "fast_vs_explicit": float(np.max(np.abs(fast - direct))),
                "identity_score_cancellation": float(np.max(np.abs(evidence(pair) - centered_form))),
                "neighborhood_conditional_log_probability": float(np.max(np.abs(evidence(pair) - ce_form))),
                "antisymmetric_invisibility": float(np.max(np.abs(evidence(pair + antisymmetric) - evidence(pair)))),
                "transpose_invariance": float(np.max(np.abs(evidence(pair.transpose(1, 0, 2)) - evidence(pair)))),
                "joint_relabeling": float(np.max(np.abs(evidence(pair[permutation][:, permutation]) - evidence(pair)))),
            }
            if max(errors.values()) > 1e-12:
                raise AssertionError(errors)
            checks.append({"seed": seed, "m": m, "categories": 4, "errors": errors})

    ranks = []
    for m in range(2, 9):
        basis = []
        for j in range(m - 1):
            u = np.eye(m)[j] - np.eye(m)[-1]
            for k in range(m - 1):
                v = np.eye(m)[k] - np.eye(m)[-1]
                basis.append(np.outer(u, v))
        operator = np.column_stack([swap_deltas(b) for b in basis])
        rank = int(np.linalg.matrix_rank(operator, tol=1e-10))
        expected_rank = m * (m - 1) // 2
        kernel = (m - 1) ** 2 - rank
        expected_kernel = (m - 1) * (m - 2) // 2
        if rank != expected_rank or kernel != expected_kernel:
            raise AssertionError("centered-table rank formula failed")
        ranks.append({"m": m, "centered_dimension": (m - 1) ** 2,
                      "swap_delta_rank": rank, "antisymmetric_kernel_dimension": kernel})

    cycle = np.array([[0., 1., -1.], [-1., 0., 1.], [1., -1., 0.]])[:, :, None]
    permutations = list(itertools.permutations(range(3)))
    global_scores = np.array([cycle[np.array(p), np.arange(3)].mean(axis=0) for p in permutations])
    full_evidence = global_scores[0] - logsumexp(global_scores) + math.log(len(global_scores))
    if not np.allclose(evidence(cycle), 0.0, atol=1e-12) or abs(float(full_evidence[0])) < 0.1:
        raise AssertionError("cycle boundary witness failed")

    witness = np.array([[2., .4, -.2], [.1, -.5, 1.5], [.3, 1., .6]])[:, :, None]
    local_at_each = np.array([evidence(witness[np.array(p)]) for p in permutations])
    full_at_each = np.array([
        witness[np.array(p), np.arange(3)].mean(axis=0) -
        logsumexp(np.array([witness[np.array(q), np.arange(3)].mean(axis=0) for q in permutations])) +
        math.log(len(permutations)) for p in permutations])
    local_mass = float(np.exp(local_at_each).mean())
    full_mass = float(np.exp(full_at_each).mean())
    if abs(local_mass - 1.0) < 1e-4 or abs(full_mass - 1.0) > 1e-12:
        raise AssertionError("global-normalization boundary witness failed")

    return {
        "schema_version": 1, "status": "generic_local_neighborhood_limits_verified",
        "checks": checks, "rank_checks": ranks,
        "maximum_identity_error": max(max(c["errors"].values()) for c in checks),
        "cycle_witness": {"matrix": cycle[:, :, 0].tolist(),
                          "local_evidence": float(evidence(cycle)[0]),
                          "global_scores": global_scores[:, 0].tolist(),
                          "full_orbit_evidence": float(full_evidence[0]),
                          "already_reported_by_concurrent_v14": True},
        "global_normalization_witness": {"matrix": witness[:, :, 0].tolist(),
                                         "mean_exp_local_evidence_over_all_assignments": local_mass,
                                         "mean_exp_full_evidence_over_all_assignments": full_mass,
                                         "interpretation": "local conditional normalization holds; global uniform-orbit normalization need not"},
        "scope": "anonymous arrays and operator properties only; no production Torch rerun",
        "novelty_claim": "none; the derived properties do not establish historical priority",
        "new_fit": False, "new_domain_predictions": False, "holdout_access": False
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    result = probe()
    Path(args.output).write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"status": result["status"], "checks": len(result["checks"]),
                      "rank_checks": len(result["rank_checks"]),
                      "maximum_identity_error": result["maximum_identity_error"],
                      "normalization_witness": result["global_normalization_witness"]}))


if __name__ == "__main__":
    main()
