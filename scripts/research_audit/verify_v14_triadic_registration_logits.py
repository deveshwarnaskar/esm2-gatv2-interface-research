#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np


def center3(x: np.ndarray) -> np.ndarray:
    m_a = x.mean(axis=0, keepdims=True)
    m_t = x.mean(axis=1, keepdims=True)
    m_g = x.mean(axis=2, keepdims=True)
    m_at = x.mean(axis=(0, 1), keepdims=True)
    m_ag = x.mean(axis=(0, 2), keepdims=True)
    m_tg = x.mean(axis=(1, 2), keepdims=True)
    grand = x.mean(axis=(0, 1, 2), keepdims=True)
    return x - m_a - m_t - m_g + m_at + m_ag + m_tg - grand


def evidence(x: np.ndarray) -> np.ndarray:
    centered = center3(x)
    m = x.shape[1]
    idx = np.arange(m)
    return centered[:, idx, idx].mean(axis=1)


def softmax(x: np.ndarray) -> np.ndarray:
    z = x - np.max(x)
    e = np.exp(z)
    return e / e.sum()


def main(output: Path) -> None:
    rng = np.random.default_rng(14)
    n_aa, m = 20, 5

    aa = rng.normal(size=(n_aa, 1, 1))
    target = rng.normal(size=(1, m, 1))
    geom = rng.normal(size=(1, 1, m))
    aa_target = rng.normal(size=(n_aa, m, 1))
    aa_geom = rng.normal(size=(n_aa, 1, m))
    target_geom = rng.normal(size=(1, m, m))
    lower_order = 0.3 + aa + target + geom + aa_target + aa_geom + target_geom
    lower_evidence = evidence(lower_order)

    u = rng.normal(size=(n_aa, 1, 1))
    v = rng.normal(size=(1, m, 1))
    w = rng.normal(size=(1, 1, m))
    triadic = u * v * w
    triadic_evidence = evidence(triadic)

    registration_perm = np.array([2, 4, 1, 0, 3])
    reregs = triadic[:, registration_perm, :]
    reregs_evidence = evidence(reregs)

    joint_order = np.array([4, 1, 3, 0, 2])
    joint_reordered = triadic[:, joint_order, :][:, :, joint_order]
    joint_reordered_evidence = evidence(joint_reordered)

    base_logits = rng.normal(size=n_aa)
    base_probs = softmax(base_logits)
    zero_gate_probs = softmax(base_logits + 0.0 * triadic_evidence)
    open_gate_probs = softmax(base_logits + np.tanh(0.7) * triadic_evidence)

    assertions = {
        "all_lower_order_terms_annihilated": float(np.max(np.abs(lower_evidence))) < 1e-10,
        "genuine_three_way_interaction_survives": float(np.linalg.norm(triadic_evidence)) > 1e-6,
        "residual_logits_sum_zero_over_amino_acids": abs(float(triadic_evidence.sum())) < 1e-10,
        "changing_registration_changes_residual": float(np.linalg.norm(triadic_evidence - reregs_evidence)) > 1e-6,
        "joint_edge_reordering_invariant": float(np.max(np.abs(triadic_evidence - joint_reordered_evidence))) < 1e-10,
        "zero_gate_recovers_base_probabilities": float(np.max(np.abs(base_probs - zero_gate_probs))) == 0.0,
        "open_gate_changes_distribution": float(np.max(np.abs(base_probs - open_gate_probs))) > 1e-8,
    }

    payload = {
        "schema_version": 1,
        "seed": 14,
        "amino_acids": n_aa,
        "neighborhood_size": m,
        "all_assertions_pass": all(assertions.values()),
        "assertions": assertions,
        "checks": {
            "lower_order_max_abs": float(np.max(np.abs(lower_evidence))),
            "three_way_evidence_norm": float(np.linalg.norm(triadic_evidence)),
            "residual_sum": float(triadic_evidence.sum()),
            "registration_change_norm": float(np.linalg.norm(triadic_evidence - reregs_evidence)),
            "joint_reorder_max_abs": float(np.max(np.abs(triadic_evidence - joint_reordered_evidence))),
            "zero_gate_probability_max_abs": float(np.max(np.abs(base_probs - zero_gate_probs))),
            "open_gate_probability_max_abs": float(np.max(np.abs(base_probs - open_gate_probs))),
            "tensor_cells": int(n_aa * m * m),
        },
        "biological_model_fit": False,
        "novelty_claim": "NONE",
    }

    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(payload, indent=2) + "\n")
    print(json.dumps(payload, indent=2))
    if not payload["all_assertions_pass"]:
        raise SystemExit(1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    main(args.output)
