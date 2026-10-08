#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np


def logmeanexp(x: np.ndarray, axis: int = -1) -> np.ndarray:
    m = np.max(x, axis=axis, keepdims=True)
    return np.log(np.mean(np.exp(x - m), axis=axis)) + np.squeeze(m, axis=axis)


def softmax(x: np.ndarray) -> np.ndarray:
    z = x - np.max(x)
    e = np.exp(z)
    return e / e.sum()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", required=True)
    ap.add_argument("--seed", type=int, default=13)
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    n_aa, k = 20, 6
    scores = rng.normal(size=(n_aa, k))
    actual = scores[:, 0]
    lme = logmeanexp(scores, axis=1)
    ratio = actual - lme
    arithmetic = actual - scores.mean(axis=1)

    invariant_base = rng.normal(size=n_aa)
    invariant = np.repeat(invariant_base[:, None], k, axis=1)
    invariant_ratio = invariant[:, 0] - logmeanexp(invariant, axis=1)

    candidate_shift = rng.normal(size=n_aa)
    shifted = scores + candidate_shift[:, None]
    shifted_ratio = shifted[:, 0] - logmeanexp(shifted, axis=1)

    # High-dispersion witness: arithmetic and log-mean-exp centering differ.
    witness = np.zeros((n_aa, k))
    witness[:, 0] = 1.0
    witness[:, 1] = 6.0
    witness_ratio = witness[:, 0] - logmeanexp(witness, axis=1)
    witness_arith = witness[:, 0] - witness.mean(axis=1)

    prior_logits = rng.normal(size=n_aa)
    p0 = softmax(prior_logits)
    p = softmax(np.log(p0) + ratio)

    density_identity_error = float(
        np.max(np.abs(np.exp(ratio) - np.exp(actual) / np.mean(np.exp(scores), axis=1)))
    )
    common_shift_error = float(np.max(np.abs(ratio - shifted_ratio)))
    invariant_error = float(np.max(np.abs(invariant_ratio)))
    upper_bound_margin = float(math.log(k) - np.max(ratio))
    jensen_gap_min = float(np.min(arithmetic - ratio))
    witness_difference = float(np.max(np.abs(witness_ratio - witness_arith)))

    assertions = {
        "registration_invariant_scores_give_zero_evidence": invariant_error < 1e-12,
        "candidate_specific_common_shift_cancels": common_shift_error < 1e-12,
        "density_ratio_identity_holds": density_identity_error < 1e-12,
        "identity_included_upper_bound_holds": upper_bound_margin >= -1e-12,
        "logmeanexp_evidence_not_greater_than_arithmetic_centering": jensen_gap_min >= -1e-12,
        "high_dispersion_witness_separates_v13_from_arithmetic_centering": witness_difference > 0.5,
        "final_distribution_normalized": abs(float(p.sum()) - 1.0) < 1e-12,
        "final_distribution_positive": bool(np.all(p > 0)),
    }

    report = {
        "schema_version": 1,
        "seed": args.seed,
        "novelty_claim": "NONE",
        "biological_model_fit": False,
        "orbit_size": k,
        "assertions": assertions,
        "all_assertions_pass": all(assertions.values()),
        "checks": {
            "registration_invariant_max_abs": invariant_error,
            "candidate_shift_invariance_max_abs": common_shift_error,
            "density_ratio_identity_max_abs": density_identity_error,
            "upper_bound_margin": upper_bound_margin,
            "minimum_jensen_gap_arithmetic_minus_v13": jensen_gap_min,
            "high_dispersion_v13_vs_arithmetic_max_abs": witness_difference,
            "final_probability_sum": float(p.sum()),
            "max_v13_evidence": float(np.max(ratio)),
            "log_orbit_size": float(math.log(k)),
        },
        "interpretation": [
            "V13 is an explicit matched-registration likelihood ratio, not hidden-state arithmetic centering.",
            "The algebraic restriction is real, but likelihood-ratio and log-sum-exp machinery are generic prior art.",
            "This verifier establishes no biological usefulness and no historical novelty."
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
