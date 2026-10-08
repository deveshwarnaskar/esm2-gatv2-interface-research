#!/usr/bin/env python3
"""Check categorical comparison algebra using anonymous arrays only.

No source datasets, domain sequences, model weights, training, or predictions.
This executable is evidence for an audit, not an implementation of a candidate.
"""
import argparse
import json
from pathlib import Path

import numpy as np


def center(x):
    return x - x.mean(axis=-1, keepdims=True)


def softmax(x):
    e = np.exp(x - x.max(axis=-1, keepdims=True))
    return e / e.sum(axis=-1, keepdims=True)


def maximum(x):
    return float(np.max(np.abs(x)))


def graph_summary(n, edges):
    incidence = np.zeros((len(edges), n))
    for row, (a, b) in enumerate(edges):
        incidence[row, a] = -1
        incidence[row, b] = 1
    rank = int(np.linalg.matrix_rank(incidence))
    return {
        "nodes": n, "edges": len(edges), "incidence_rank": rank,
        "components": n - rank, "independent_cycle_constraints": len(edges) - rank,
    }


def run(seed):
    rng = np.random.default_rng(seed)
    categories, contexts = 5, 4
    f = center(rng.normal(size=(contexts, categories)))
    # d[a,b] is the category field for destination b minus source a.
    d = f[None, :, :] - f[:, None, :]
    identity = maximum(d[np.arange(contexts), np.arange(contexts)])
    swap = maximum(d + d.transpose(1, 0, 2))
    path = max(maximum(d[a, b] + d[b, c] - d[a, c])
               for a in range(contexts) for b in range(contexts) for c in range(contexts))
    recovered = d[0]
    reconstructed = recovered[None, :, :] - recovered[:, None, :]
    recovery = maximum(d - reconstructed)
    assert max(identity, swap, path, recovery) < 1e-12

    # Antisymmetry and identity alone permit nonzero cycle sums.
    v = center(np.array([1., -1., 0., 0., 0.]))
    cyclic = np.zeros((3, 3, categories))
    for a, b in [(0, 1), (1, 2), (2, 0)]:
        cyclic[a, b], cyclic[b, a] = v, -v
    cycle = cyclic[0, 1] + cyclic[1, 2] + cyclic[2, 0]
    anchored = cyclic[0]
    cyclic_reconstruction = anchored[None, :, :] - anchored[:, None, :]
    assert maximum(cyclic + cyclic.transpose(1, 0, 2)) == 0
    assert maximum(cycle) == 3 and maximum(cyclic - cyclic_reconstruction) == 3

    # A four-cycle has no triangles. Triangle checks alone are vacuous here.
    square_edges = [(0, 1), (1, 2), (2, 3), (3, 0)]
    square = graph_summary(4, square_edges)
    assert square["independent_cycle_constraints"] == 1
    square_cycle = 4 * v
    assert maximum(square_cycle) == 4

    prior = np.log(softmax(rng.normal(size=categories)))
    distributions = softmax(prior + f)
    delta = d[0, 1]
    relative = softmax(prior + delta)
    transported = softmax(np.log(distributions[0]) + delta)
    destination_error = maximum(transported - distributions[1])
    reference_error = maximum(relative - distributions[1])
    alternate_reference = softmax(prior + d[2, 1])
    assert destination_error < 1e-12 and reference_error > 1e-4
    assert maximum(relative - alternate_reference) > 1e-4
    assert maximum(softmax(prior + d[0, 0]) - softmax(prior)) < 1e-12

    # Qualitative order is preserved by positive scaling; probabilities are not.
    contrasts = delta[1:] - delta[0]
    scaled = 4 * contrasts
    assert np.all(np.sign(contrasts) == np.sign(scaled))
    scale_probability_change = maximum(softmax(prior + delta) - softmax(prior + 4 * delta))
    assert scale_probability_change > 1e-4

    # Category-common offsets are a softmax gauge, category-specific ones are not.
    common = rng.normal(size=(contexts, 1))
    gauged = d + common[None, :, :] - common[:, None, :]
    assert maximum(center(gauged) - d) < 1e-12
    hidden = center(np.array([.2, -.1, .4, -.2, -.3]))
    unobserved = d.copy()
    # A component-specific category field changes only comparisons across components.
    component_shift = np.array([0., 0., 1., 1.])[:, None] * hidden
    changed_f = f + component_shift
    changed_d = changed_f[None, :, :] - changed_f[:, None, :]
    assert maximum(changed_d[0, 1] - unobserved[0, 1]) < 1e-12
    assert maximum(changed_d[2, 3] - unobserved[2, 3]) < 1e-12
    assert maximum(changed_d[0, 2] - unobserved[0, 2]) > .1
    tree = graph_summary(4, [(0, 1), (1, 2), (2, 3)])
    disconnected = graph_summary(4, [(0, 1), (2, 3)])
    assert tree["independent_cycle_constraints"] == 0
    assert disconnected["components"] == 2

    return {
        "schema_version": 1, "seed": seed, "categories": categories, "contexts": contexts,
        "scope": "anonymous_categorical_algebra_only",
        "identity_error": identity, "swap_error": swap, "path_error": path,
        "potential_reconstruction_error": recovery,
        "antisymmetric_counterexample_cycle_error": maximum(cycle),
        "antisymmetric_counterexample_reconstruction_error": maximum(cyclic - cyclic_reconstruction),
        "triangle_free_square_cycle_error": maximum(square_cycle),
        "probability_transport_destination_error": destination_error,
        "prior_rebased_relative_vs_destination_error": reference_error,
        "relative_distribution_reference_change": maximum(relative - alternate_reference),
        "positive_scale_preserves_qualitative_order": True,
        "positive_scale_changes_probabilities": scale_probability_change,
        "category_gauge_centering_error": maximum(center(gauged) - d),
        "observed_disconnected_edge_error": max(maximum(changed_d[a,b] - d[a,b]) for a,b in [(0,1),(2,3)]),
        "unobserved_cross_component_change": maximum(changed_d[0,2] - d[0,2]),
        "graphs": {"tree": tree, "square": square, "disconnected": disconnected},
        "all_checks_passed": True,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--seed", type=int, default=20261008)
    args = parser.parse_args()
    result = run(args.seed)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    print(json.dumps({"all_checks_passed": True, "output": str(args.output), "seed": args.seed}))


if __name__ == "__main__":
    main()
