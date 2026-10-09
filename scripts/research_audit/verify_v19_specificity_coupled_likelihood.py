#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path
import numpy as np


def logsumexp(x: np.ndarray, axis: int = -1) -> np.ndarray:
    m = np.max(x, axis=axis, keepdims=True)
    return np.squeeze(m, axis=axis) + np.log(np.sum(np.exp(x - m), axis=axis))


def normalize_log_probs(x: np.ndarray) -> np.ndarray:
    return x - logsumexp(x, axis=-1)[..., None]


def design_log_probs(log_p0: np.ndarray, energy: np.ndarray) -> np.ndarray:
    return normalize_log_probs(log_p0[None, :, :] + energy)


def specificity_score(log_p0: np.ndarray, energy: np.ndarray, native: np.ndarray) -> np.ndarray:
    logp = design_log_probs(log_p0, energy)
    n_targets, n_pos, _ = energy.shape
    idx = np.arange(n_pos)
    target_ll = logp[:, idx, native].sum(axis=1)
    base_ll = log_p0[idx, native].sum()
    return target_ll - base_ll


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument('--output', required=True)
    p.add_argument('--seed', type=int, default=1919)
    a = p.parse_args()
    rng = np.random.default_rng(a.seed)

    k, n, aa = 6, 9, 20
    log_p0 = normalize_log_probs(rng.normal(size=(n, aa)))
    native = rng.integers(0, aa, size=n)
    energy = rng.normal(scale=0.45, size=(k, n, aa))

    logp = design_log_probs(log_p0, energy)
    score = specificity_score(log_p0, energy, native)
    idx = np.arange(n)
    direct_ratio = logp[:, idx, native].sum(1) - log_p0[idx, native].sum()
    llr_error = float(np.max(np.abs(score - direct_ratio)))

    # A target/position-specific scalar added to every AA is a forbidden shortcut:
    # it must cancel from both the AA distribution and the target score.
    scalar = rng.normal(size=(k, n, 1))
    shifted = energy + scalar
    shift_prob_error = float(np.max(np.abs(design_log_probs(log_p0, shifted) - logp)))
    shift_score_error = float(np.max(np.abs(specificity_score(log_p0, shifted, native) - score)))

    # If the residual is target invariant, target retrieval must be exactly uniform.
    common = rng.normal(scale=0.4, size=(1, n, aa))
    invariant = np.repeat(common, k, axis=0)
    invariant_score = specificity_score(log_p0, invariant, native)
    invariant_gap = float(np.max(invariant_score) - np.min(invariant_score))
    logits = invariant_score - logsumexp(invariant_score[None, :], axis=1)[0]
    invariant_ce = float(-logits[0])
    uniform_ce = float(np.log(k))

    # Zero interaction exactly recovers the frozen/base prior and zero specificity score.
    zero = np.zeros_like(energy)
    zero_prob_error = float(np.max(np.abs(design_log_probs(log_p0, zero) - log_p0[None, :, :])))
    zero_score_norm = float(np.linalg.norm(specificity_score(log_p0, zero, native)))

    # A controlled target-specific native-AA interaction must alter both design probability
    # and the exact same target-retrieval score, showing the coupling is not a separate head.
    coupled = np.zeros_like(energy)
    correct = 0
    strength = 1.25
    coupled[correct, idx, native] = strength
    coupled_logp = design_log_probs(log_p0, coupled)
    coupled_score = specificity_score(log_p0, coupled, native)
    native_prob_gain = float(np.mean(np.exp(coupled_logp[correct, idx, native]) - np.exp(log_p0[idx, native])))
    retrieval_margin = float(coupled_score[correct] - np.max(coupled_score[1:]))

    # Finite-difference check: perturb one correct-target/native-AA energy. The derivative
    # of the retrieval score equals 1-p(native), and the same parameter changes design p.
    pos = 2
    eps = 1e-6
    e_plus = coupled.copy(); e_plus[correct, pos, native[pos]] += eps
    e_minus = coupled.copy(); e_minus[correct, pos, native[pos]] -= eps
    fd = float((specificity_score(log_p0, e_plus, native)[correct]
                - specificity_score(log_p0, e_minus, native)[correct]) / (2 * eps))
    expected_grad = float(1.0 - np.exp(coupled_logp[correct, pos, native[pos]]))
    grad_error = abs(fd - expected_grad)

    checks = {
        'llr_identity_max_abs_error': llr_error,
        'target_scalar_shift_probability_error': shift_prob_error,
        'target_scalar_shift_score_error': shift_score_error,
        'target_invariant_score_gap': invariant_gap,
        'target_invariant_contrastive_ce': invariant_ce,
        'uniform_ce_log_k': uniform_ce,
        'zero_energy_base_recovery_error': zero_prob_error,
        'zero_energy_specificity_score_norm': zero_score_norm,
        'controlled_native_probability_gain': native_prob_gain,
        'controlled_target_retrieval_margin': retrieval_margin,
        'shared_energy_gradient_error': grad_error,
    }
    assertions = {
        'specificity_score_is_exact_conditional_likelihood_ratio': llr_error < 1e-12,
        'target_only_scalar_shortcut_cancels': shift_prob_error < 1e-12 and shift_score_error < 1e-12,
        'target_invariant_energy_cannot_win_retrieval': invariant_gap < 1e-12 and abs(invariant_ce - uniform_ce) < 1e-12,
        'zero_energy_exactly_recovers_base_prior': zero_prob_error < 1e-12 and zero_score_norm < 1e-12,
        'same_energy_changes_generation_and_specificity': native_prob_gain > 1e-4 and retrieval_margin > 1e-3,
        'shared_energy_gradient_identity': grad_error < 1e-6,
    }
    report = {
        'schema_version': 1,
        'seed': a.seed,
        'candidate': 'V19 specificity-coupled likelihood-ratio inverse folding',
        'all_assertions_pass': bool(all(assertions.values())),
        'assertions': {x: bool(y) for x, y in assertions.items()},
        'checks': checks,
        'novelty_claim': 'NONE',
        'biological_model_fit': False,
        'interpretation': [
            'The target score is not an auxiliary classifier: it is exactly the log-likelihood ratio induced by the same per-AA conditional distribution used for design.',
            'Target-only scalar shortcuts cancel exactly, and target-invariant residuals cannot improve a contrastive target-choice loss.',
            'Conditional EBMs, likelihood ratios, contrastive learning, target-aware inverse folding and antibody-antigen retrieval are established prior art; only the tied protein-design composition remains a candidate distinction.',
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
