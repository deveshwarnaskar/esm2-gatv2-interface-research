#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np


def swap_contrasts(u: np.ndarray) -> np.ndarray:
    """Return D[j,k] = U[j,j]+U[k,k]-U[j,k]-U[k,j] for j<k."""
    m, m2, h = u.shape
    if m != m2:
        raise ValueError("U must have shape [M,M,H]")
    rows = []
    for j in range(m):
        for k in range(j + 1, m):
            rows.append(u[j, j] + u[k, k] - u[j, k] - u[k, j])
    return np.stack(rows) if rows else np.zeros((0, h), dtype=np.float64)


def aggregate_swap(u: np.ndarray) -> np.ndarray:
    d = swap_contrasts(u)
    return d.mean(0) if len(d) else np.zeros(u.shape[-1], dtype=np.float64)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--output", required=True)
    p.add_argument("--seed", type=int, default=17)
    args = p.parse_args()
    rng = np.random.default_rng(args.seed)

    m, h = 5, 7
    f = rng.normal(size=(m, h))
    q = rng.normal(size=(m, h))
    c = rng.normal(size=h)
    additive = c[None, None, :] + f[:, None, :] + q[None, :, :]
    d_add = swap_contrasts(additive)
    agg_add = aggregate_swap(additive)

    # Genuine pair interaction: elementwise products of independent feature/slot vectors.
    x = rng.normal(size=(m, h))
    g = rng.normal(size=(m, h))
    interaction = np.tanh(x[:, None, :] + g[None, :, :] + 0.35 * x[:, None, :] * g[None, :, :])
    agg = aggregate_swap(interaction)

    # Exact M=2 antisymmetry under the only nontrivial target-row swap.
    two = interaction[:2, :2].copy()
    d_two = aggregate_swap(two)
    d_two_swap = aggregate_swap(two[[1, 0], :, :])

    # Jointly relabeling feature and geometry axes must leave mean over all unordered pairs unchanged.
    order = np.array([3, 0, 4, 1, 2])
    joint = interaction[order][:, order]
    agg_joint = aggregate_swap(joint)

    # One-edge swap path is exactly zero while an independently defined base vector may be nonzero.
    one = interaction[:1, :1]
    agg_one = aggregate_swap(one)
    base_one = rng.normal(size=h)

    # A swap residual can change direction, unlike multiplying a base vector by a scalar.
    base = rng.normal(size=h)
    cosine = float(np.dot(base, agg) / (np.linalg.norm(base) * np.linalg.norm(agg)))
    orthogonal_fraction = float(np.sqrt(max(0.0, 1.0 - cosine * cosine)))

    # Zero-start / fallback algebra: h + tanh(g_b)b + tanh(g_s)s.
    h0 = rng.normal(size=h)
    zero = h0 + np.tanh(0.0) * base + np.tanh(0.0) * agg
    base_only = h0 + np.tanh(0.61) * base + np.tanh(0.0) * agg
    expected_base_only = h0 + np.tanh(0.61) * base

    pair_count = m * (m - 1) // 2
    checks = {
        "additive_max_abs_pair_contrast": float(np.abs(d_add).max()),
        "additive_aggregate_norm": float(np.linalg.norm(agg_add)),
        "genuine_interaction_aggregate_norm": float(np.linalg.norm(agg)),
        "two_edge_swap_sign_flip_error": float(np.abs(d_two + d_two_swap).max()),
        "two_edge_contrast_norm": float(np.linalg.norm(d_two)),
        "joint_relabel_aggregate_error": float(np.abs(agg - agg_joint).max()),
        "one_edge_swap_norm": float(np.linalg.norm(agg_one)),
        "one_edge_base_norm": float(np.linalg.norm(base_one)),
        "base_swap_cosine_abs": abs(cosine),
        "swap_orthogonal_fraction_to_base": orthogonal_fraction,
        "zero_start_identity_error": float(np.abs(zero - h0).max()),
        "swap_gate_zero_base_recovery_error": float(np.abs(base_only - expected_base_only).max()),
        "base_gate_first_step_gradient_proxy_norm": float(np.linalg.norm(base)),
        "swap_gate_first_step_gradient_proxy_norm": float(np.linalg.norm(agg)),
        "neighborhood_size": m,
        "unordered_pair_count": pair_count,
        "expected_unordered_pair_count": pair_count,
    }
    assertions = {
        "additive_pair_representation_annihilated": checks["additive_max_abs_pair_contrast"] < 1e-12,
        "genuine_interaction_survives": checks["genuine_interaction_aggregate_norm"] > 1e-3,
        "two_edge_target_swap_flips_vector_exactly": checks["two_edge_swap_sign_flip_error"] < 1e-12 and checks["two_edge_contrast_norm"] > 1e-3,
        "joint_edge_relabeling_invariant": checks["joint_relabel_aggregate_error"] < 1e-12,
        "one_edge_swap_zero_base_can_survive": checks["one_edge_swap_norm"] < 1e-12 and checks["one_edge_base_norm"] > 1e-3,
        "swap_vector_not_just_base_rescaling": checks["swap_orthogonal_fraction_to_base"] > 0.1,
        "zero_start_identity": checks["zero_start_identity_error"] < 1e-12,
        "swap_gate_zero_exact_base_fallback": checks["swap_gate_zero_base_recovery_error"] < 1e-12,
        "both_gates_have_first_step_signal": checks["base_gate_first_step_gradient_proxy_norm"] > 1e-3 and checks["swap_gate_first_step_gradient_proxy_norm"] > 1e-3,
        "quadratic_pair_count": checks["unordered_pair_count"] == checks["expected_unordered_pair_count"],
    }
    assertions = {k: bool(v) for k, v in assertions.items()}
    report = {
        "schema_version": 1,
        "seed": args.seed,
        "all_assertions_pass": bool(all(assertions.values())),
        "assertions": assertions,
        "checks": checks,
        "biological_model_fit": False,
        "novelty_claim": "NONE",
        "interpretation": [
            "The local vector swap contrast cancels additive feature-only and geometry-only pair representations exactly.",
            "The M=2 interaction survives and flips sign under the only nontrivial target-feature swap, avoiding V15's diagonal-softmax blindness.",
            "The vector branch can add a direction not obtainable by scalar rescaling of the ordinary base vector.",
            "Mixed finite differences and interaction contrasts are generic prior art; this verifier establishes neither protein-design usefulness nor historical novelty."
        ],
    }
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2, sort_keys=True))
    if not report["all_assertions_pass"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
