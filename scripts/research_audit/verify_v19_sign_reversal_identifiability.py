#!/usr/bin/env python3
from __future__ import annotations
import json
from pathlib import Path
import numpy as np


def log_softmax(x):
    y = x - np.max(x)
    return y - np.log(np.exp(y).sum())


def mut_effect(logp, wt, mut):
    return float(logp[mut] - logp[wt])


def main():
    rng = np.random.default_rng(1919)
    A, P = 20, 7
    base = rng.normal(size=A)
    q = rng.normal(size=A)
    r = rng.normal(size=(P, A))
    r -= r.mean(axis=0, keepdims=True)  # exact partner-panel identifiability constraint
    wt, mut = 3, 14

    lp = np.stack([log_softmax(base + q + r[p]) for p in range(P)])
    d = np.array([mut_effect(lp[p], wt, mut) for p in range(P)])
    expected = (r[:, mut] - r[:, wt])
    expected -= 0.0
    common = (base[mut]-base[wt]) + (q[mut]-q[wt])
    single_err = float(np.max(np.abs(d - (common + expected))))

    pair_err = 0.0
    for p in range(P):
        for k in range(P):
            lhs = d[p] - d[k]
            rhs = (r[p, mut]-r[p, wt]) - (r[k, mut]-r[k, wt])
            pair_err = max(pair_err, abs(lhs-rhs))

    # gauge test: add any partner-independent amino-acid preference; paired contrast must not change
    gauge = rng.normal(size=A)
    lp2 = np.stack([log_softmax(base + q + gauge + r[p]) for p in range(P)])
    d2 = np.array([mut_effect(lp2[p], wt, mut) for p in range(P)])
    contrast = d[:, None] - d[None, :]
    contrast2 = d2[:, None] - d2[None, :]
    gauge_err = float(np.max(np.abs(contrast-contrast2)))

    # normalized distribution remains valid and centered residual gauge is exact
    probs = np.exp(lp)
    prob_err = float(np.max(np.abs(probs.sum(axis=1)-1.0)))
    center_err = float(np.max(np.abs(r.mean(axis=0))))

    out = {
        "candidate": "V19 sign-reversal identifiable normalized partner residual",
        "all_assertions_pass": all(x < 1e-12 for x in [single_err,pair_err,gauge_err,prob_err,center_err]),
        "checks": {
            "single_partner_decomposition_max_abs_error": single_err,
            "cross_partner_cancellation_max_abs_error": pair_err,
            "partner_independent_gauge_invariance_max_abs_error": gauge_err,
            "probability_normalization_max_abs_error": prob_err,
            "partner_centering_max_abs_error": center_err,
        },
        "interpretation": [
            "Within-partner mutant-vs-WT log odds cancel the softmax partition exactly.",
            "Taking the same mutation contrast across two partners cancels frozen base and target-independent quality terms exactly.",
            "Partner-panel centering fixes the additive residual gauge without inventing assay magnitudes."
        ],
        "novelty_claim": "NONE",
        "biological_fit": False,
    }
    path = Path("results/v19_sign_reversal_identifiability_20261009/sanity.json")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(out, indent=2, sort_keys=True)+"\n")
    print(json.dumps(out, indent=2, sort_keys=True))
    if not out["all_assertions_pass"]:
        raise SystemExit(1)

if __name__ == "__main__":
    main()
