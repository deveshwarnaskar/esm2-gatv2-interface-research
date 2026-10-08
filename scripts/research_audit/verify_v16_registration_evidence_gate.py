#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np


def softmax(x):
    x = np.asarray(x, dtype=np.float64)
    y = np.exp(x - np.max(x))
    return y / y.sum()


def double_center(s):
    s = np.asarray(s, dtype=np.float64)
    return s - s.mean(1, keepdims=True) - s.mean(0, keepdims=True) + s.mean()


def evidence(s, eps=1e-8):
    c = double_center(s)
    e = float(np.diag(c).mean())
    rms = float(np.sqrt(np.mean(c * c) + eps))
    z = e / rms
    return float(np.tanh(z)), e, rms, c


def raw_message(s, values):
    a = softmax(np.diag(s))
    return a, a @ values


def update(message, rho, g_base, g_evidence, mode="evidence"):
    multiplier = rho if mode == "evidence" else 1.0
    gain = np.tanh(g_base) + np.tanh(g_evidence) * multiplier
    return gain * message, gain


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--output", required=True)
    p.add_argument("--seed", type=int, default=16)
    args = p.parse_args()
    rng = np.random.default_rng(args.seed)

    m, h = 5, 6
    f = rng.normal(size=m)
    q = rng.normal(size=m)
    additive = 0.4 + f[:, None] + q[None, :]
    values = rng.normal(size=(m, h))
    rho_add, e_add, _, c_add = evidence(additive)
    _, msg_add = raw_message(additive, values)
    candidate_add, _ = update(msg_add, rho_add, 0.7, -0.5, "evidence")
    expected_add = np.tanh(0.7) * msg_add

    # One-edge null retains the ordinary raw message.
    one = np.array([[2.3]])
    one_values = rng.normal(size=(1, h))
    rho_one, _, _, _ = evidence(one)
    _, msg_one = raw_message(one, one_values)
    candidate_one, _ = update(msg_one, rho_one, 0.6, 0.9, "evidence")
    expected_one = np.tanh(0.6) * msg_one

    # Exact 2-edge interaction witness and the only nontrivial target-row swap.
    two = rng.normal(size=(2, 2))
    rho_two, e_two, _, c_two = evidence(two)
    two_swap = two[[1, 0], :]
    rho_swap, e_swap, _, _ = evidence(two_swap)

    two_values = rng.normal(size=(2, h))
    _, msg_two = raw_message(two, two_values)
    _, msg_two_swap = raw_message(two_swap, two_values[[1, 0]])
    out_two, gain_two = update(msg_two, rho_two, 0.4, 0.5, "evidence")
    out_swap, gain_swap = update(msg_two_swap, rho_swap, 0.4, 0.5, "evidence")

    # Evidence path can be disabled exactly.
    generic = rng.normal(size=(4, 4))
    generic_values = rng.normal(size=(4, h))
    rho_generic, _, _, _ = evidence(generic)
    _, msg_generic = raw_message(generic, generic_values)
    recovered, recovered_gain = update(msg_generic, rho_generic, 0.55, 0.0, "evidence")
    raw_expected = np.tanh(0.55) * msg_generic

    # Jointly relabel feature and geometry axes and observed-edge values.
    perm = np.array([2, 0, 3, 1])
    joint = generic[np.ix_(perm, perm)]
    joint_values = generic_values[perm]
    rho_joint, _, _, _ = evidence(joint)
    _, msg_joint = raw_message(joint, joint_values)
    joint_out, _ = update(msg_joint, rho_joint, 0.55, -0.45, "evidence")
    original_out, _ = update(msg_generic, rho_generic, 0.55, -0.45, "evidence")

    # At zero gates the model is an exact identity residual; first-step gate
    # coefficients are message and rho*message respectively.
    base_grad_norm = float(np.linalg.norm(msg_two))
    evidence_grad_norm = float(np.linalg.norm(rho_two * msg_two))

    checks = {
        "additive_centered_max_abs": float(np.abs(c_add).max()),
        "additive_rho_abs": abs(rho_add),
        "additive_candidate_base_recovery_error": float(np.abs(candidate_add - expected_add).max()),
        "one_edge_rho_abs": abs(rho_one),
        "one_edge_base_recovery_error": float(np.abs(candidate_one - expected_one).max()),
        "two_edge_centered_diagonal_gap": float(abs(c_two[0, 0] - c_two[1, 1])),
        "two_edge_evidence": e_two,
        "two_edge_swapped_evidence": e_swap,
        "two_edge_evidence_sign_flip_error": abs(e_two + e_swap),
        "two_edge_rho": rho_two,
        "two_edge_swapped_rho": rho_swap,
        "two_edge_rho_sign_flip_error": abs(rho_two + rho_swap),
        "two_edge_gain_change_abs": abs(gain_two - gain_swap),
        "two_edge_output_change_norm": float(np.linalg.norm(out_two - out_swap)),
        "evidence_gate_zero_raw_recovery_error": float(np.abs(recovered - raw_expected).max()),
        "evidence_gate_zero_gain_error": abs(recovered_gain - np.tanh(0.55)),
        "joint_relabel_rho_error": abs(rho_generic - rho_joint),
        "joint_relabel_output_error": float(np.abs(original_out - joint_out).max()),
        "rho_generic_abs": abs(rho_generic),
        "base_gate_first_step_gradient_norm_proxy": base_grad_norm,
        "evidence_gate_first_step_gradient_norm_proxy": evidence_grad_norm,
    }
    assertions = {
        "additive_null_exact": checks["additive_centered_max_abs"] < 1e-12 and checks["additive_rho_abs"] < 1e-12,
        "additive_null_preserves_base_path": checks["additive_candidate_base_recovery_error"] < 1e-12,
        "one_edge_preserves_base_path": checks["one_edge_rho_abs"] < 1e-12 and checks["one_edge_base_recovery_error"] < 1e-12,
        "two_edge_assignment_evidence_survives_v15_collapse": checks["two_edge_centered_diagonal_gap"] < 1e-12 and abs(e_two) > 1e-6,
        "two_edge_swap_flips_evidence": checks["two_edge_evidence_sign_flip_error"] < 1e-12 and checks["two_edge_rho_sign_flip_error"] < 1e-9,
        "two_edge_swap_changes_gain_and_output": checks["two_edge_gain_change_abs"] > 1e-3 and checks["two_edge_output_change_norm"] > 1e-3,
        "evidence_path_can_be_disabled_exactly": checks["evidence_gate_zero_raw_recovery_error"] < 1e-12 and checks["evidence_gate_zero_gain_error"] < 1e-12,
        "joint_relabel_invariant": checks["joint_relabel_rho_error"] < 1e-12 and checks["joint_relabel_output_error"] < 1e-12,
        "normalized_evidence_is_bounded": checks["rho_generic_abs"] <= 1.0,
        "both_gates_have_nonzero_first_step_signal_on_witness": base_grad_norm > 1e-6 and evidence_grad_norm > 1e-6,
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
            "V16 retains the ordinary message path and uses registration interaction only as a separately gated gain.",
            "The exact two-edge interaction discarded by V15 diagonal softmax survives as a signed neighborhood statistic.",
            "Residual gating, normalization, counterfactual evidence and double centering are generic prior art; this is not a novelty proof."
        ],
    }
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps(report, indent=2, sort_keys=True))
    if not report["all_assertions_pass"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
