#!/usr/bin/env python3
from __future__ import annotations

import argparse
import itertools
import json
import math
from pathlib import Path

import numpy as np


def logmeanexp(values: np.ndarray) -> float:
    m = float(np.max(values))
    return m + math.log(float(np.mean(np.exp(values - m))))


def brute_log_partition(scores: np.ndarray) -> float:
    m = scores.shape[0]
    vals = []
    cols = np.arange(m)
    for p in itertools.permutations(range(m)):
        vals.append(float(scores[np.asarray(p), cols].mean()))
    return logmeanexp(np.asarray(vals, dtype=np.float64))


def permanent_bruteforce(w: np.ndarray) -> float:
    m = w.shape[0]
    cols = np.arange(m)
    return sum(float(np.prod(w[np.asarray(p), cols])) for p in itertools.permutations(range(m)))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", required=True)
    ap.add_argument("--seed", type=int, default=31)
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    checks = []
    max_error = 0.0
    for m in range(2, 8):
        scores = rng.normal(size=(m, m))
        brute = brute_log_partition(scores)
        w = np.exp(scores / m)
        perm = permanent_bruteforce(w)
        via_perm = math.log(perm) - math.lgamma(m + 1)
        err = abs(brute - via_perm)
        max_error = max(max_error, err)
        checks.append({
            "m": m,
            "permutations": math.factorial(m),
            "brute_logmeanexp": brute,
            "permanent_identity": via_perm,
            "abs_error": err,
        })

    growth = {str(m): math.factorial(m) for m in (6, 8, 10, 12, 15, 20)}
    report = {
        "schema_version": 1,
        "seed": args.seed,
        "novelty_claim": "NONE",
        "biological_model_fit": False,
        "identity": "Z = mean_pi exp(mean_k A[pi(k),k]) = perm(exp(A/M))/M!",
        "max_abs_identity_error": max_error,
        "all_identity_checks_pass": max_error < 1e-12,
        "checks": checks,
        "factorial_orbit_sizes": growth,
        "decision": "EXACT_FULL_PERMUTATION_LOG_PARTITION_IS_A_PERMANENT_PROBLEM",
        "interpretation": [
            "The exact V13 one-to-one matched-registration null is a matrix permanent partition function.",
            "Exact brute-force permutation enumeration grows factorially; standard exact permanent algorithms remain exponential in neighbourhood size.",
            "Approximating or replacing this null would define a different computational architecture and must be audited separately before fitting."
        ],
    }
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps(report, indent=2, sort_keys=True))
    if not report["all_identity_checks_pass"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
