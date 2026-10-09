"""Generic category-centering audit on anonymous finite tensors.

No production models, sequences, labels from a domain dataset or new predictions.
The theorem concerns fixed shared tensors, category-independent linear pooling
and a single scalar gate across the normalized categories.
"""

import argparse
import json
from pathlib import Path

import numpy as np


def center(x, axis):
    return x - x.mean(axis=axis, keepdims=True)


def readouts(tensor):
    two_axis = center(center(tensor, 1), 2)
    three_axis = center(two_axis, 0)
    idx = np.arange(tensor.shape[1])
    return two_axis[:, idx, idx].mean(axis=1), three_axis[:, idx, idx].mean(axis=1)


def log_softmax(scores):
    shifted = scores - np.max(scores)
    return shifted - np.log(np.exp(shifted).sum())


def probe():
    cases = []
    derivative_checks = []
    gates = (-0.8, 0.0, 0.3, 0.9)
    for seed in (0, 7, 17, 37, 20261008):
        rng = np.random.default_rng(seed)
        for categories in (2, 4, 7):
            for m in range(1, 7):
                tensor = rng.normal(size=(categories, m, m))
                baseline = rng.normal(size=categories)
                r2, r3 = readouts(tensor)
                projected = r2 - r2.mean()
                residual_error = float(np.max(np.abs(r3 - projected)))
                for gate in gates:
                    logp2 = log_softmax(baseline + gate * r2)
                    logp3 = log_softmax(baseline + gate * r3)
                    nll_error = float(np.max(np.abs(logp2 - logp3)))
                    probability_error = float(np.max(np.abs(np.exp(logp2) - np.exp(logp3))))
                    if max(residual_error, nll_error, probability_error) > 1e-12:
                        raise AssertionError("category-centering equivalence failed")
                    cases.append({"seed": seed, "categories": categories, "m": m, "gate": gate,
                                  "residual_projection_error": residual_error,
                                  "log_probability_and_all_class_nll_error": nll_error,
                                  "probability_error": probability_error})
                if categories == 4 and m == 3:
                    direction = rng.normal(size=tensor.shape)
                    epsilon = 1e-5
                    losses = []
                    for t in (tensor + epsilon * direction, tensor - epsilon * direction):
                        q2, q3 = readouts(t)
                        losses.append([-log_softmax(baseline + 0.3 * q2)[0],
                                       -log_softmax(baseline + 0.3 * q3)[0]])
                    derivatives = (np.array(losses[0]) - np.array(losses[1])) / (2 * epsilon)
                    error = float(abs(derivatives[0] - derivatives[1]))
                    if error > 1e-8:
                        raise AssertionError("finite directional derivative mismatch")
                    derivative_checks.append({"seed": seed, "error": error})

    rank_checks = []
    for categories in (2, 3, 5):
        for m in range(2, 6):
            outputs = []
            for c in range(categories - 1):
                u = np.eye(categories)[c] - np.eye(categories)[-1]
                for j in range(m - 1):
                    v = np.eye(m)[j] - np.eye(m)[-1]
                    for k in range(m - 1):
                        w = np.eye(m)[k] - np.eye(m)[-1]
                        tensor = u[:, None, None] * v[None, :, None] * w[None, None, :]
                        outputs.append(readouts(tensor)[1])
            operator = np.column_stack(outputs)
            rank = int(np.linalg.matrix_rank(operator, tol=1e-10))
            dimension = (categories - 1) * (m - 1) ** 2
            kernel = dimension - rank
            if rank != categories - 1 or kernel != (categories - 1) * ((m - 1) ** 2 - 1):
                raise AssertionError("pure-tensor readout rank formula failed")
            rank_checks.append({"categories": categories, "m": m,
                                "pure_tensor_dimension": dimension, "readout_rank": rank,
                                "kernel_dimension": kernel})

    # A genuine three-axis tensor can be nonzero while diagonal pooling erases it.
    category = np.array([-1., 0., 1.])
    skew = np.array([[0., 1., -1.], [-1., 0., 1.], [1., -1., 0.]])
    cycle_tensor = category[:, None, None] * skew[None]
    _, cycle_residual = readouts(cycle_tensor)
    if np.linalg.norm(cycle_tensor) < 1.0 or np.max(np.abs(cycle_residual)) > 1e-12:
        raise AssertionError("nonzero pure interaction invisibility witness failed")

    # Qualify the theorem: centering a corrected subset changes its mass against
    # uncorrected categories if a larger softmax is used.
    context = np.array([[1., -1.], [-1., 1.]])
    subset_tensor = np.broadcast_to(context, (3, 2, 2)).copy()
    r2, r3 = readouts(subset_tensor)
    baseline = np.array([.2, -.4, .8])
    outside = np.array([.6, -.8])
    gate = .7
    full2 = np.exp(log_softmax(np.r_[baseline + gate * r2, outside]))
    full3 = np.exp(log_softmax(np.r_[baseline + gate * r3, outside]))
    canonical_error = float(np.max(np.abs(log_softmax(baseline + gate * r2) -
                                          log_softmax(baseline + gate * r3))))
    full_error = float(np.max(np.abs(full2 - full3)))
    if canonical_error > 1e-12 or full_error < 0.01:
        raise AssertionError("restricted-versus-full normalization boundary failed")

    return {
        "schema_version": 1, "status": "category_centering_equivalence_verified",
        "theorem": "r3 = r2 - mean_categories(r2); softmax(b + scalar*r3) = softmax(b + scalar*r2)",
        "conditions": ["same arbitrary finite score tensor", "uniform axis centering",
                       "category-independent linear diagonal pooling",
                       "gate scalar shared across normalized categories", "normalization over those categories"],
        "cases": cases, "number_of_probability_checks": len(cases),
        "maximum_residual_projection_error": max(x["residual_projection_error"] for x in cases),
        "maximum_log_probability_and_nll_error": max(x["log_probability_and_all_class_nll_error"] for x in cases),
        "maximum_probability_error": max(x["probability_error"] for x in cases),
        "directional_derivative_checks": derivative_checks, "rank_checks": rank_checks,
        "invisible_pure_tensor_witness": {"category_vector": category.tolist(), "matrix": skew.tolist(),
                                         "tensor_norm": float(np.linalg.norm(cycle_tensor)),
                                         "pooled_residual": cycle_residual.tolist()},
        "normalization_boundary": {"two_axis_readout": r2.tolist(), "three_axis_readout": r3.tolist(),
                                   "restricted_log_probability_error": canonical_error,
                                   "full_probability_max_difference": full_error,
                                   "corrected_subset_mass_two_axis": float(full2[:3].sum()),
                                   "corrected_subset_mass_three_axis": float(full3[:3].sum()),
                                   "full_nll_difference_for_class_zero": float(-np.log(full3[0]) + np.log(full2[0]))},
        "decision": "extra category centering is a gauge choice for relative probabilities under the stated conditions",
        "not_established": ["identity with the original hidden-space V12 implementation",
                            "identical training trajectories under full-vocabulary loss",
                            "historical first-ever composition", "domain benefit"],
        "new_fit": False, "new_domain_predictions": False, "holdout_access": False
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    result = probe()
    Path(args.output).write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({key: result[key] for key in ("status", "number_of_probability_checks",
                     "maximum_probability_error", "maximum_log_probability_and_nll_error",
                     "normalization_boundary")}))


if __name__ == "__main__":
    main()
