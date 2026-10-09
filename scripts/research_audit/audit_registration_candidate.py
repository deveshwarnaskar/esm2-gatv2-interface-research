"""Independent anonymous witnesses for a fixed registration-contrast candidate.

No domain data, sequence model, outcome labels or optimization are used. The
production source is inspected separately; this script does not execute it.
"""

import argparse
import itertools
import json
import math
from pathlib import Path

import numpy as np


def double_center(pair):
    return (pair - pair.mean(axis=1, keepdims=True)
            - pair.mean(axis=0, keepdims=True) + pair.mean(axis=(0, 1)))


def contrast(pair):
    m = len(pair)
    return pair[np.arange(m), np.arange(m)].mean(axis=0) - pair.mean(axis=(0, 1))


def orbit_contrast(pair):
    m = len(pair)
    idx = np.arange(m)
    values = [pair[np.array(p), idx].mean(axis=0)
              for p in itertools.permutations(range(m))]
    return pair[idx, idx].mean(axis=0) - np.mean(values, axis=0)


def silu(x):
    return x / (1 + np.exp(-x))


def pair_messages(query, targets, slots, key_weight, edge_weight, output_weight):
    # Same pair-function form as the inspected source, with anonymous arrays.
    joint = (query[None, None, :] + (targets @ key_weight)[:, None, :]
             + (slots @ edge_weight)[None, :, :])
    return silu(joint) @ output_weight


def maximum_error(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b))))


def run_seed(seed):
    rng = np.random.default_rng(seed)
    sizes = []
    for m in [2, 3, 4, 5]:
        pair = rng.normal(size=(m, m, 3))
        centered = double_center(pair)
        idx = np.arange(m)
        readout = contrast(pair)
        additive = (rng.normal(size=(m, 1, 3))
                    + rng.normal(size=(1, m, 3)) + rng.normal(size=(1, 1, 3)))
        permutation = rng.permutation(m)
        offdiag_mean = (pair.sum(axis=(0, 1)) - pair[idx, idx].sum(axis=0)) / (m*(m-1))
        offdiag_contrast = pair[idx, idx].mean(axis=0) - offdiag_mean
        sizes.append({
            "slots": m,
            "complete_orbit_size": math.factorial(m),
            "orbit_error": maximum_error(readout, orbit_contrast(pair)),
            "centered_diagonal_error": maximum_error(readout, centered[idx, idx].mean(axis=0)),
            "additive_null_error": maximum_error(contrast(additive), 0),
            "joint_reordering_error": maximum_error(readout, contrast(pair[permutation][:, permutation])),
            "offdiagonal_rescaling_error": maximum_error(offdiag_contrast, m/(m-1)*readout),
            "row_center_error": maximum_error(centered.mean(axis=1), 0),
            "column_center_error": maximum_error(centered.mean(axis=0), 0),
        })

    m, d, h, out = 4, 2, 5, 3
    query = rng.normal(size=h)
    targets, slots = rng.normal(size=(m, d)), rng.normal(size=(m, d))
    key, edge, output = rng.normal(size=(d, h)), rng.normal(size=(d, h)), rng.normal(size=(h, out))
    pair = pair_messages(query, targets, slots, key, edge, output)
    idx = np.arange(m)
    def scalar(k, method):
        p = pair_messages(query, targets, slots, k, edge, output)
        if method == "fast": return contrast(p).sum()
        if method == "centered": return double_center(p)[idx, idx].mean(axis=0).sum()
        return orbit_contrast(p).sum()
    eps = 1e-6
    plus, minus = key.copy(), key.copy()
    plus[0, 0] += eps
    minus[0, 0] -= eps
    gradients = {method: float((scalar(plus, method)-scalar(minus, method))/(2*eps))
                 for method in ["fast", "centered", "orbit"]}
    coefficient = np.eye(m)/m - np.ones((m, m))/(m*m)
    value_from_signed_measure = np.einsum("jk,jkd->d", coefficient, pair)
    neural = {
        "signed_measure_error": maximum_error(value_from_signed_measure, contrast(pair)),
        "neural_orbit_error": maximum_error(orbit_contrast(pair), contrast(pair)),
        "finite_difference_gradient_error": max(abs(gradients["fast"]-v) for v in gradients.values()),
        "finite_difference_gradients": gradients,
        "identical_features_null_error": maximum_error(contrast(pair_messages(query, np.repeat(targets[:1], m, axis=0), slots, key, edge, output)), 0),
        "identical_slots_null_error": maximum_error(contrast(pair_messages(query, targets, np.repeat(slots[:1], m, axis=0), key, edge, output)), 0),
    }
    assert max(v for row in sizes for k, v in row.items() if k.endswith("error")) < 1e-10
    assert max(v for k, v in neural.items() if k.endswith("error") and "gradient" not in k) < 1e-10
    assert neural["finite_difference_gradient_error"] < 1e-7
    return {"seed": seed, "size_checks": sizes, "neural_pair_checks": neural}


def boundary_checks():
    hidden = np.array([[0., 1., -1.], [-1., 0., 1.], [1., -1., 0.]])[:, :, None]
    invisible = contrast(hidden)
    changed = contrast(hidden[np.array([1, 2, 0])])
    assert np.linalg.norm(hidden)>1 and maximum_error(invisible, 0)==0 and maximum_error(changed, 0)>0.9
    ranks = []
    for m in [2, 3, 4, 5]:
        center = np.eye(m) - np.ones((m, m))/m
        rank = int(np.linalg.matrix_rank(np.kron(center, center)))
        assert rank == (m-1)**2
        ranks.append({"slots": m, "centered_matrix_dimension": rank, "readout_rank_per_output": 1, "readout_kernel_dimension": rank-1})

    # Exact finite-population enumerations; this is not a significance test.
    sampling = []
    for m in [2, 3, 4, 5]:
        correlated = []
        for sample in itertools.product([-1., 1.], repeat=m):
            x = np.array(sample)
            correlated.append(float(contrast((x[:, None]*x[None, :])[:, :, None])[0]))
        expectation = float(np.mean(correlated))
        assert abs(expectation-(1-1/m)) < 1e-12
        sampling.append({"slots": m, "population_dependence_contrast": 1., "expected_empirical_contrast": expectation, "finite_size_multiplier": 1-1/m})
    independent = []
    for sample in itertools.product(list(itertools.product([-1., 1.], repeat=2)), repeat=3):
        x, y = np.array(sample).T
        independent.append(float(contrast((x[:, None]*y[None, :])[:, :, None])[0]))
    assert abs(np.mean(independent)) < 1e-12 and np.std(independent)>0

    scores = np.array([[0., 2.], [1., 0.]])
    values = np.array([[1., 2.], [3., 4.]])
    numerators, denominators = [], []
    for p in itertools.permutations(range(2)):
        ex = np.exp(scores[np.array(p), np.arange(2)])
        numerators.append(float((ex*values[np.array(p), np.arange(2)]).sum()))
        denominators.append(float(ex.sum()))
    mean_ratios = float(np.mean(np.array(numerators)/denominators))
    ratio_means = float(np.mean(numerators)/np.mean(denominators))
    assert abs(mean_ratios-ratio_means)>1e-3

    def scalar_nonlinear(t, g):
        a, b = np.array([-t, t]), np.array([-g, g])
        return float(contrast(silu(a[:, None]+b[None, :])[:, :, None])[0])
    small, large = scalar_nonlinear(1., 1.), scalar_nonlinear(2., 2.)
    assert abs(large-4*small)>0.1
    # A zero-mean hidden correction need not have a zero-mean probability effect.
    two = np.array([[1., -1.], [-1., 1.]])[:, :, None]
    corrections = [float(contrast(two[np.array(p)])[0])
                   for p in itertools.permutations(range(2))]
    sigmoid = lambda x: float(1/(1+np.exp(-x)))
    base_probability = sigmoid(1.)
    mean_probability = float(np.mean([sigmoid(1.+c) for c in corrections]))
    assert abs(np.mean(corrections))<1e-12
    assert abs(mean_probability-base_probability)>0.01
    return {
        "nonzero_centered_interaction_can_have_zero_observed_readout": {"matrix_norm": float(np.linalg.norm(hidden)), "observed_readout": invisible.tolist(), "reassigned_readout": changed.tolist()},
        "readout_dimension_checks": ranks,
        "finite_size_checks": sampling,
        "independent_binary_sample": {"slots": 3, "enumerated_samples": len(independent), "mean": float(np.mean(independent)), "standard_deviation": float(np.std(independent)), "maximum_absolute_realization": float(np.max(np.abs(independent)))},
        "normalized_attention_boundary": {"mean_of_ratios": mean_ratios, "ratio_of_means": ratio_means, "difference": abs(mean_ratios-ratio_means), "pair_pooling_is_full_normalized_attention_orbit": False},
        "nonlinear_not_fixed_scalar_bilinear": {"small_input_contrast": small, "doubled_input_contrast": large, "bilinear_prediction": 4*small, "fixed_raw_scalar_bilinear_equivalence": False},
        "downstream_probability_boundary": {"orbit_mean_correction": float(np.mean(corrections)), "base_probability": base_probability, "orbit_mean_probability": mean_probability, "probability_change": abs(mean_probability-base_probability), "zero_mean_hidden_implies_zero_mean_probability_effect": False},
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    result = {"schema_version": 1, "status": "anonymous_registration_contract_checks_passed", "scope": "anonymous matrix/operator witnesses; production source not executed", "novelty_claim": "none", "numpy_version": np.__version__, "seed_results": [run_seed(s) for s in [0, 7, 17, 37, 20261008]], "boundaries": boundary_checks(), "domain_training": False, "domain_predictions": False, "holdout_access": False}
    path = Path(args.output)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(result, indent=2, sort_keys=True)+"\n")
    print(json.dumps({"status": result["status"], "seeds": len(result["seed_results"]), "output": str(path)}))


if __name__ == "__main__":
    main()
