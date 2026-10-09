#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path
import numpy as np


def pairwise_mean_contrast(u: np.ndarray) -> np.ndarray:
    m = u.shape[0]
    rows = []
    for j in range(m):
        for k in range(j + 1, m):
            rows.append(u[j, j] + u[k, k] - u[j, k] - u[k, j])
    if not rows:
        return np.zeros(u.shape[-1], dtype=u.dtype)
    return np.mean(np.stack(rows), axis=0)


def centered_diag(u: np.ndarray) -> np.ndarray:
    m = u.shape[0]
    diag_mean = np.mean(np.stack([u[j, j] for j in range(m)]), axis=0)
    grand_mean = u.mean(axis=(0, 1))
    return diag_mean - grand_mean


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument('--output', required=True)
    p.add_argument('--seed', type=int, default=1717)
    args = p.parse_args()
    rng = np.random.default_rng(args.seed)

    checks = []
    max_abs = 0.0
    for m in range(2, 9):
        for _ in range(20):
            u = rng.normal(size=(m, m, 11))
            lhs = pairwise_mean_contrast(u)
            rhs = (2.0 * m / (m - 1.0)) * centered_diag(u)
            err = float(np.max(np.abs(lhs - rhs)))
            max_abs = max(max_abs, err)
        checks.append({'m': m, 'max_abs_error': max_abs})

    out = {
        'schema_version': 1,
        'seed': args.seed,
        'identity': 'mean_{j<k}(Ujj+Ukk-Ujk-Ukj) = 2M/(M-1) * (mean_j Ujj - mean_{j,k} Ujk)',
        'equivalent_to_double_centered_diagonal_pooling': max_abs < 1e-12,
        'max_abs_error': max_abs,
        'biological_model_fit': False,
        'novelty_claim': 'NONE',
        'decision': 'V17_LINEAR_PAIR_AGGREGATION_COLLAPSES_TO_V12_STYLE_CENTERED_REGISTRATION_RESIDUAL',
        'checks': checks,
    }
    path = Path(args.output)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(out, indent=2, sort_keys=True) + '\n', encoding='utf-8')
    print(json.dumps(out, indent=2, sort_keys=True))
    if not out['equivalent_to_double_centered_diagonal_pooling']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
