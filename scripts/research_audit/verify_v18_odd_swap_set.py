#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path
import numpy as np


def swap_contrasts(u: np.ndarray) -> np.ndarray:
    m, m2, h = u.shape
    if m != m2:
        raise ValueError('U must be [M,M,H]')
    rows = []
    for j in range(m):
        for k in range(j + 1, m):
            rows.append(u[j, j] + u[k, k] - u[j, k] - u[k, j])
    return np.stack(rows) if rows else np.zeros((0, h), dtype=u.dtype)


def v17_linear(u: np.ndarray) -> np.ndarray:
    d = swap_contrasts(u)
    return d.mean(0) if len(d) else np.zeros(u.shape[-1], dtype=u.dtype)


def v18_odd_set(u: np.ndarray, w: np.ndarray) -> np.ndarray:
    d = swap_contrasts(u)
    if not len(d):
        return np.zeros(w.shape[1], dtype=u.dtype)
    return np.tanh(d @ w).mean(0)


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument('--output', required=True)
    p.add_argument('--seed', type=int, default=1818)
    a = p.parse_args()
    rng = np.random.default_rng(a.seed)

    m, h, z = 5, 7, 9
    w = rng.normal(size=(h, z)) / np.sqrt(h)

    f = rng.normal(size=(m, h))
    g = rng.normal(size=(m, h))
    c = rng.normal(size=h)
    additive = c[None, None, :] + f[:, None, :] + g[None, :, :]
    add_out = v18_odd_set(additive, w)

    x = rng.normal(size=(m, h))
    y = rng.normal(size=(m, h))
    interaction = np.tanh(x[:, None, :] + y[None, :, :] + 0.6 * x[:, None, :] * y[None, :, :])
    genuine = v18_odd_set(interaction, w)

    two = interaction[:2, :2].copy()
    two_swap = two[[1, 0], :, :]
    two_out = v18_odd_set(two, w)
    two_swap_out = v18_odd_set(two_swap, w)

    order = np.array([3, 0, 4, 1, 2])
    relabeled = interaction[order][:, order]
    relabel_out = v18_odd_set(relabeled, w)

    one = interaction[:1, :1]
    one_out = v18_odd_set(one, w)

    # Construct two M=3 pair tensors with identical V17 linear summary but
    # different pair-resolved contrast distributions. Diagonals stay fixed and
    # the total off-diagonal sum stays fixed, so diagonal-minus-grand-mean is unchanged.
    u1 = rng.normal(size=(3, 3, h))
    u2 = u1.copy()
    shift = rng.normal(size=h) * 1.7
    u2[0, 1] += shift
    u2[1, 0] += shift
    u2[0, 2] -= shift
    u2[2, 0] -= shift
    v17_same = float(np.max(np.abs(v17_linear(u1) - v17_linear(u2))))
    v18_diff = float(np.linalg.norm(v18_odd_set(u1, w) - v18_odd_set(u2, w)))

    d = swap_contrasts(interaction)
    phi = np.tanh(d @ w)
    nonlinearity_gap = float(np.linalg.norm(np.tanh((2.0 * d) @ w).mean(0) - 2.0 * phi.mean(0)))

    checks = {
        'additive_output_norm': float(np.linalg.norm(add_out)),
        'genuine_output_norm': float(np.linalg.norm(genuine)),
        'two_edge_sign_flip_error': float(np.max(np.abs(two_out + two_swap_out))),
        'two_edge_output_norm': float(np.linalg.norm(two_out)),
        'joint_relabel_error': float(np.max(np.abs(genuine - relabel_out))),
        'one_edge_output_norm': float(np.linalg.norm(one_out)),
        'same_v17_linear_summary_error': v17_same,
        'different_v18_output_norm': v18_diff,
        'nonlinearity_gap': nonlinearity_gap,
    }
    assertions = {
        'additive_null_exact': checks['additive_output_norm'] < 1e-12,
        'genuine_interaction_survives': checks['genuine_output_norm'] > 1e-4,
        'two_edge_swap_antisymmetry': checks['two_edge_sign_flip_error'] < 1e-12 and checks['two_edge_output_norm'] > 1e-4,
        'joint_edge_relabel_invariant': checks['joint_relabel_error'] < 1e-12,
        'one_edge_swap_path_zero': checks['one_edge_output_norm'] < 1e-12,
        'not_determined_by_v17_linear_summary': checks['same_v17_linear_summary_error'] < 1e-12 and checks['different_v18_output_norm'] > 1e-4,
        'nonlinear_not_linear_rescaling': checks['nonlinearity_gap'] > 1e-4,
    }
    report = {
        'schema_version': 1,
        'seed': a.seed,
        'candidate': 'V18 odd nonlinear set encoder over pairwise swap-contrast vectors',
        'all_assertions_pass': bool(all(assertions.values())),
        'assertions': {k: bool(v) for k, v in assertions.items()},
        'checks': checks,
        'biological_model_fit': False,
        'novelty_claim': 'NONE',
        'interpretation': [
            'The shared odd nonlinear map preserves exact additive-null and two-edge swap antisymmetry.',
            'Unlike V17 linear averaging, V18 can distinguish pair tensors with the same diagonal-minus-grand-mean statistic.',
            'Odd MLPs, DeepSets, mixed finite differences, hyperedge encoders and residual branches are generic prior art; only the exact protein-interface composition is under consideration.',
        ],
    }
    out = Path(a.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n', encoding='utf-8')
    print(json.dumps(report, indent=2, sort_keys=True))
    if not report['all_assertions_pass']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
