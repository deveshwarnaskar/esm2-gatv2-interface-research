#!/usr/bin/env python3
"""Anonymous categorical mechanism checks; no domain data or model fitting.

The numerical witnesses accompany the derivations in
docs/CATEGORY_HEAD_MECHANISM_VERDICT_20261008.md. They are not novelty proofs.
"""

import argparse
import json
from pathlib import Path

import numpy as np


def softmax(x):
    e = np.exp(x - np.max(x, axis=-1, keepdims=True))
    return e / e.sum(axis=-1, keepdims=True)


def incidence(nodes, edges):
    result = np.zeros((len(edges), nodes))
    for row, (source, destination) in enumerate(edges):
        result[row, source] = -1
        result[row, destination] = 1
    return result


def components(nodes, edges):
    adjacent = [set() for _ in range(nodes)]
    for a, b in edges:
        adjacent[a].add(b)
        adjacent[b].add(a)
    unseen = set(range(nodes))
    count = 0
    while unseen:
        count += 1
        stack = [unseen.pop()]
        while stack:
            for child in adjacent[stack.pop()]:
                if child in unseen:
                    unseen.remove(child)
                    stack.append(child)
    return count


def rank(x):
    return int(np.linalg.matrix_rank(x))


def max_error(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b))))


def check_seed(seed):
    rng = np.random.default_rng(seed)
    contexts, categories = 3, 4
    field = rng.normal(size=(contexts, categories))
    prior_logits = rng.normal(size=categories)
    prior = softmax(prior_logits)
    probabilities = softmax(np.log(prior)[None, :] + field)
    product_form = prior[None, :] * np.exp(field)
    product_form /= product_form.sum(axis=1, keepdims=True)
    ref_category = 0
    category_scores = field - field[:, [ref_category]]

    # A vector field becomes a scalar scorer by indexing its category.
    # Conversely any fixed-reference table becomes a vector with reference zero.
    scalar_table = rng.normal(size=(contexts, categories - 1))
    reconstructed = np.column_stack([np.zeros(contexts), scalar_table])
    reconstructed_probabilities = softmax(reconstructed)
    recovered = (np.log(reconstructed_probabilities[:, 1:]) -
                 np.log(reconstructed_probabilities[:, [ref_category]]))
    recovered_field_scores = (np.log(probabilities[:, 1:]) -
                              np.log(probabilities[:, [ref_category]]) -
                              (np.log(prior[1:]) - np.log(prior[ref_category])))
    cycled = (field[:, 1] - field[:, 0]) + (field[:, 2] - field[:, 1])
    direct = field[:, 2] - field[:, 0]

    context_edges = [(0, 1), (0, 2)]
    category_edges = [(0, 1), (0, 2), (0, 3)]
    operator = np.kron(incidence(contexts, context_edges),
                       incidence(categories, category_edges))
    contrasts = operator @ field.ravel()
    shared_category_shift = rng.normal(size=categories)
    category_gauge = rng.normal(size=(contexts, 1))
    shifted = field + shared_category_shift[None, :] + category_gauge
    shifted_probabilities = softmax(np.log(prior)[None, :] + shifted)

    # Exact absolute log-odds at context zero anchor the category-common field.
    anchors = np.zeros((categories - 1, contexts * categories))
    anchors[:, :categories] = incidence(categories, category_edges)
    anchored = np.vstack([operator, anchors])
    singular_values = np.linalg.svd(operator, compute_uv=False)
    result = {
        "seed": seed,
        "product_form_error": max_error(probabilities, product_form),
        "vector_to_scalar_error": max_error(
            category_scores[:, 1:], recovered_field_scores),
        "scalar_to_vector_error": max_error(recovered, scalar_table),
        "category_path_error": max_error(cycled, direct),
        "shared_field_contrast_error": max_error(
            operator @ shifted.ravel(), contrasts),
        "shared_field_probability_change": max_error(
            probabilities, shifted_probabilities),
        "complete_crossed_operator_rank": rank(operator),
        "complete_crossed_operator_nullity": contexts * categories - rank(operator),
        "nonzero_singular_values": singular_values.tolist(),
        "rank_with_one_context_log_odds_anchor": rank(anchored),
        "nullity_with_anchor": contexts * categories - rank(anchored),
    }
    for key in ("product_form_error", "vector_to_scalar_error",
                "scalar_to_vector_error", "category_path_error",
                "shared_field_contrast_error"):
        assert result[key] < 1e-12, (key, result[key])
    assert result["shared_field_probability_change"] > 1e-3
    assert result["complete_crossed_operator_rank"] == 6
    assert result["complete_crossed_operator_nullity"] == 6
    assert result["rank_with_one_context_log_odds_anchor"] == 9
    assert result["nullity_with_anchor"] == contexts
    return result


def graph_design_checks():
    outputs = []
    designs = [
        (3, 4, [(0, 1), (0, 2)], [(0, 1), (0, 2), (0, 3)]),
        (4, 5, [(0, 1), (2, 3)], [(0, 1), (1, 2), (3, 4)]),
        (5, 4, [(0, 1), (1, 2), (2, 0), (3, 4)], [(0, 1), (1, 2)]),
    ]
    for t, k, context_edges, category_edges in designs:
        c_t = components(t, context_edges)
        c_k = components(k, category_edges)
        operator = np.kron(incidence(t, context_edges),
                           incidence(k, category_edges))
        expected = (t - c_t) * (k - c_k)
        actual = rank(operator)
        assert actual == expected
        outputs.append({
            "contexts": t, "categories": k,
            "context_components": c_t, "category_components": c_k,
            "rows": len(operator), "rank": actual,
            "expected_rank": expected, "nullity": t * k - actual,
        })
    complete = np.kron(incidence(3, [(0, 1), (0, 2)]),
                       incidence(4, [(0, 1), (0, 2), (0, 3)]))
    incomplete = complete[:-1]
    assert rank(incomplete) == rank(complete) - 1
    category_cycle = incidence(3, [(0, 1), (1, 2), (2, 0)])
    nonpotential_scores = np.ones(3)
    potential, *_ = np.linalg.lstsq(category_cycle, nonpotential_scores, rcond=None)
    cycle_residual = float(np.linalg.norm(category_cycle @ potential - nonpotential_scores))
    assert abs(cycle_residual - np.sqrt(3)) < 1e-12
    return {"cartesian_designs": outputs,
            "one_missing_crossed_row_rank": rank(incomplete),
            "cartesian_formula_applies_to_incomplete_rows": False,
            "arbitrary_pair_cycle_least_squares_residual": cycle_residual}


def nonlinear_measurement_checks():
    offsets = np.array([-1.5, 0.5])
    delta_common = 0.8

    def sigmoid(x):
        return 1 / (1 + np.exp(-x))

    def contrast(shared_baseline):
        changes = sigmoid(shared_baseline + delta_common + offsets) - sigmoid(
            shared_baseline + offsets)
        return float(changes[1] - changes[0])

    d0, d1 = contrast(0), contrast(2)
    additive_changes = (delta_common + offsets) - offsets
    assert abs(d0) > 1e-3
    assert abs(d1 - d0) > 1e-3
    assert abs(additive_changes[1] - additive_changes[0]) < 1e-12

    latent = np.array([-1.0, 0.2, 1.7])
    scale = 3.0
    measurements = sigmoid(latent)
    reparameterized_measurements = sigmoid((scale * latent) / scale)
    probabilities = softmax(latent)
    rescaled_probabilities = softmax(scale * latent)
    response_error = max_error(measurements, reparameterized_measurements)
    probability_change = max_error(probabilities, rescaled_probabilities)
    assert response_error < 1e-12
    assert probability_change > 0.05
    return {
        "pure_common_change_after_nonlinear_decoder": d0,
        "same_common_change_different_baseline": d1,
        "pure_common_change_after_additive_decoder": float(
            additive_changes[1] - additive_changes[0]),
        "latent_scale_decoder_compensation_error": response_error,
        "latent_scale_category_probability_change": probability_change,
        "interpretation": "measurement fit alone does not calibrate latent softmax",
    }


def run():
    seeds = [0, 7, 17, 27, 20261008]
    return {
        "schema_version": 1,
        "status": "all_anonymous_mechanism_checks_passed",
        "scope": "anonymous categories; no domain predictions or training",
        "novelty_claim": "none",
        "numpy_version": np.__version__,
        "seed_checks": [check_seed(s) for s in seeds],
        "graph_design_checks": graph_design_checks(),
        "nonlinear_measurement_checks": nonlinear_measurement_checks(),
        "equivalence_scope": {
            "fixed_background_reference": True,
            "identical_available_input_information": True,
            "unrestricted_finite_table_function_classes": True,
            "neural_parameter_or_optimization_equivalence_proved": False,
            "arbitrary_pair_scores_equivalent_to_category_field": False,
            "real_measurement_to_probability_bridge_established": False,
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    output = run()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"status": output["status"],
                      "seeds": len(output["seed_checks"]),
                      "output": str(args.output)}))
