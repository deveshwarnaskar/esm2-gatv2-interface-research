#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np


def softmax(x):
    x = np.asarray(x, dtype=np.float64)
    y = np.exp(x - x.max())
    return y / y.sum()


def double_center(s):
    s = np.asarray(s, dtype=np.float64)
    return s - s.mean(1, keepdims=True) - s.mean(0, keepdims=True) + s.mean()


def message(scores, values, centered):
    s = double_center(scores) if centered else scores
    a = softmax(np.diag(s))
    return a, a @ values


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', required=True)
    ap.add_argument('--seed', type=int, default=15)
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)
    m, h = 5, 7

    # Additive compatibility contains no target-feature x geometry interaction.
    f = rng.normal(size=m)
    q = rng.normal(size=m)
    additive = 0.37 + f[:, None] + q[None, :]
    values = rng.normal(size=(m, h))
    centered_add = double_center(additive)
    a_add, msg_add = message(additive, values, True)
    expected_uniform = values.mean(0)

    # A genuine interaction that depends jointly on feature and slot.
    x = rng.normal(size=(m, 3))
    g = rng.normal(size=(m, 3))
    interaction = x @ g.T + 0.2 * f[:, None] - 0.1 * q[None, :]
    a_raw, msg_raw = message(interaction, values, False)
    a_ctr, msg_ctr = message(interaction, values, True)

    # Re-register target features while leaving slot values fixed.
    perm = np.array([1, 2, 3, 4, 0])
    interaction_perm = interaction[perm]
    values_perm = values[perm]
    a_perm, msg_perm = message(interaction_perm, values_perm, True)

    # Jointly relabeling feature and slot axes should preserve the physical result
    # when values are reordered with observed edges.
    relabel = np.array([3, 0, 4, 1, 2])
    joint = interaction[np.ix_(relabel, relabel)]
    vals_joint = values[relabel]
    a_joint, msg_joint = message(joint, vals_joint, True)

    # One-edge case: purified score is zero, but ordinary value still passes.
    s1 = np.array([[4.2]])
    v1 = rng.normal(size=(1, h))
    a1, msg1 = message(s1, v1, True)

    checks = {
        'additive_centered_max_abs': float(np.abs(centered_add).max()),
        'additive_attention_uniform_max_abs': float(np.abs(a_add - np.full(m, 1/m)).max()),
        'additive_value_message_error': float(np.abs(msg_add - expected_uniform).max()),
        'interaction_attention_change_l1_raw_vs_centered': float(np.abs(a_raw-a_ctr).sum()),
        'interaction_message_change_norm_raw_vs_centered': float(np.linalg.norm(msg_raw-msg_ctr)),
        'reregistration_message_change_norm': float(np.linalg.norm(msg_ctr-msg_perm)),
        'joint_relabel_message_error': float(np.abs(msg_ctr-msg_joint).max()),
        'one_edge_attention': float(a1[0]),
        'one_edge_value_error': float(np.abs(msg1-v1[0]).max()),
    }
    assertions = {
        'additive_scores_annihilated_for_routing': checks['additive_centered_max_abs'] < 1e-12,
        'additive_scores_give_uniform_attention': checks['additive_attention_uniform_max_abs'] < 1e-12,
        'unpurified_values_still_flow_under_null': checks['additive_value_message_error'] < 1e-12,
        'genuine_interaction_changes_centered_vs_raw_routing': checks['interaction_attention_change_l1_raw_vs_centered'] > 1e-3,
        'genuine_interaction_changes_centered_vs_raw_message': checks['interaction_message_change_norm_raw_vs_centered'] > 1e-3,
        'changing_registration_changes_message': checks['reregistration_message_change_norm'] > 1e-3,
        'joint_relabel_is_invariant': checks['joint_relabel_message_error'] < 1e-12,
        'one_edge_neighborhood_is_not_dead': abs(checks['one_edge_attention']-1.0) < 1e-12 and checks['one_edge_value_error'] < 1e-12,
    }
    out = {
        'schema_version': 1,
        'seed': args.seed,
        'all_assertions_pass': bool(all(assertions.values())),
        'assertions': assertions,
        'checks': checks,
        'biological_model_fit': False,
        'novelty_claim': 'NONE',
        'interpretation': [
            'V15 purifies only attention routing scores; ordinary value content remains available.',
            'The mathematical restriction is real but double-centering and attention are generic prior art.',
            'This synthetic gate establishes no protein-design usefulness or historical originality.'
        ]
    }
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    Path(args.output).write_text(json.dumps(out, indent=2, sort_keys=True)+'\n')
    print(json.dumps(out, indent=2, sort_keys=True))
    if not out['all_assertions_pass']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
