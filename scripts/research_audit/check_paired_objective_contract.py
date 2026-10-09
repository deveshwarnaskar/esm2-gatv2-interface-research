#!/usr/bin/env python3
"""Anonymous categorical algebra audit; no sequences, assay labels, or fitting."""
import argparse
import json
from pathlib import Path
import numpy as np


def softmax(x):
    e = np.exp(x - np.max(x, axis=-1, keepdims=True))
    return e / e.sum(axis=-1, keepdims=True)


def contrast_matrix(categories, targets, measured_categories):
    rows = []
    for a in measured_categories:
        for t in range(1, targets):
            row = np.zeros((targets, categories))
            row[t, a], row[t, 0] = 1, -1
            row[0, a], row[0, 0] = -1, 1
            rows.append(row.ravel())
    return np.asarray(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    rng = np.random.default_rng(20261008)
    k, c = 3, 20
    v = rng.normal(size=(k, c))
    weights = np.array([0.2, 0.3, 0.5])
    centered = v - weights @ v
    z0 = rng.normal(size=c)
    other_z0 = rng.normal(size=c)
    A = contrast_matrix(c, k, range(1, c))
    expected = rng.normal(size=A.shape[0])
    d = A @ v.ravel()
    prior_logits_d = A @ (v + z0).ravel()
    changed_prior_d = A @ (v + other_z0).ravel()
    centered_d = A @ centered.ravel()
    H = np.kron(np.eye(k) - np.ones((k, 1)) @ weights[None, :], np.eye(c))
    grad_raw = 2 * A.T @ (d - expected)
    grad_centered = 2 * H.T @ A.T @ (A @ H @ v.ravel() - expected)
    sparse = contrast_matrix(c, k, range(1, 6))
    full_rank = int(np.linalg.matrix_rank(A))
    sparse_rank = int(np.linalg.matrix_rank(sparse))
    # One abstract position with a zero message in target 0, nonzero in target 1.
    contact_v = np.stack([np.zeros(c), rng.normal(size=c)])
    contact_v -= contact_v.mean(axis=-1, keepdims=True)
    contact_centered = contact_v - contact_v.mean(axis=0, keepdims=True)
    # Reapplying the contact mask restores the zero but changes the contrast.
    remasked = contact_centered.copy()
    remasked[0] = 0
    contact_A = contrast_matrix(c, 2, range(1, c))
    errors = {
        'prior_addition_contrast_max_abs_error': float(np.max(np.abs(d - prior_logits_d))),
        'prior_change_contrast_max_abs_error': float(np.max(np.abs(d - changed_prior_d))),
        'target_centering_contrast_max_abs_error': float(np.max(np.abs(d - centered_d))),
        'target_centering_squared_loss_gradient_max_abs_error': float(np.max(np.abs(grad_raw - grad_centered))),
    }
    assert max(errors.values()) < 1e-12
    assert full_rank == (c - 1) * (k - 1) == 38
    assert sparse_rank == 5 * (k - 1) == 10
    prior_probability_change = float(np.max(np.abs(softmax(v + z0) - softmax(v + other_z0))))
    noncontact_change = float(np.max(np.abs(contact_centered[0])))
    remask_change = float(np.max(np.abs(contact_A @ remasked.ravel() - contact_A @ contact_v.ravel())))
    assert prior_probability_change > 0.01 and noncontact_change > 0.01 and remask_change > 0.01
    result = {
        'schema_version': 1,
        'date': '2026-10-08',
        'scope': 'anonymous categorical contract checks; not biological validation or architecture training',
        'seed': 20261008,
        'assay_labels_read': False,
        'protected_holdout_read': False,
        'algebraic_invariances': errors,
        'prior_can_change_probabilities_without_changing_primary_score': {
            'max_probability_change': prior_probability_change,
            'scope': 'same fixed residual parameters; changing regularization or inputs can change fitted parameters',
        },
        'label_identifiability': {
            'categories': c,
            'targets': k,
            'interaction_degrees_of_freedom_after_two_gauges': 38,
            'complete_reference_transition_contrast_rank': full_rank,
            'five_observed_reference_transitions_rank': sparse_rank,
            'unidentified_interaction_dimensions_in_sparse_case': 38 - sparse_rank,
            'scope': 'one position, same background, contrasts to a common reference category and target',
        },
        'interface_zero_conflict': {
            'zero_message_target_residual_before_centering': 0.0,
            'max_abs_residual_after_across_target_centering': noncontact_change,
            'max_contrast_change_if_contact_mask_reapplied': remask_change,
        },
        'single_context_panel': {'centered_residual_exactly_zero': bool(np.all((v[:1] - v[:1].mean(axis=0)) == 0))},
        'checks_passed': True,
    }
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
