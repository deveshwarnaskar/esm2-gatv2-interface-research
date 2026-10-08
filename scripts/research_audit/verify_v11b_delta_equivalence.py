#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np


def replace_site(h: np.ndarray, site: int, value: np.ndarray) -> np.ndarray:
    out = h.copy()
    out[site] = value
    return out


def offsite(x: np.ndarray, site: int) -> np.ndarray:
    out = x.copy()
    out[site] = 0.0
    return out


def random_nonlinear_adapter(
    h: np.ndarray,
    k1: np.ndarray,
    k2: np.ndarray,
    w1: np.ndarray,
    w2: np.ndarray,
    b1: np.ndarray,
    b2: np.ndarray,
) -> np.ndarray:
    # Intentionally nonlinear and cross-position mixing. The equivalence checked
    # below does not depend on this particular form; it only requires that the
    # intervention operator changes one site and leaves every other site intact.
    z1 = np.tanh((k1 @ h) @ w1.T + b1)
    z2 = np.tanh((k2 @ z1) @ w2.T + b2)
    return h + z1 + 0.5 * z2


def row_softmax(x: np.ndarray) -> np.ndarray:
    y = x - x.max(axis=1, keepdims=True)
    y = np.exp(y)
    return y / y.sum(axis=1, keepdims=True)


def run_seed(seed: int, n_pos: int = 7, width: int = 6, site: int = 3) -> dict:
    rng = np.random.default_rng(seed)
    h = rng.normal(size=(n_pos, width))
    replacement = rng.normal(size=width)
    k1 = row_softmax(rng.normal(size=(n_pos, n_pos)))
    k2 = row_softmax(rng.normal(size=(n_pos, n_pos)))
    w1 = rng.normal(scale=0.3, size=(width, width))
    w2 = rng.normal(scale=0.3, size=(width, width))
    b1 = rng.normal(scale=0.1, size=width)
    b2 = rng.normal(scale=0.1, size=width)

    def a(z: np.ndarray) -> np.ndarray:
        return random_nonlinear_adapter(z, k1, k2, w1, w2, b1, b2)

    mh = replace_site(h, site, replacement)
    ah = a(h)
    amh = a(mh)
    mah = replace_site(ah, site, replacement)

    # V11b definition: off-site projection of the composition commutator.
    lhs = offsite(amh - mah, site)

    # Since M_i leaves every j != i unchanged, Q_i M_i A(H) = Q_i A(H).
    # Therefore V11b is exactly the off-site finite-difference perturbation field.
    rhs = offsite(amh - ah, site)

    return {
        "seed": seed,
        "lhs_norm": float(np.linalg.norm(lhs)),
        "rhs_norm": float(np.linalg.norm(rhs)),
        "equivalence_error_norm": float(np.linalg.norm(lhs - rhs)),
        "max_abs_equivalence_error": float(np.max(np.abs(lhs - rhs))),
        "nontrivial_signal": bool(np.linalg.norm(lhs) > 1e-8),
        "equivalent": bool(np.allclose(lhs, rhs, atol=1e-12, rtol=1e-12)),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", required=True)
    ap.add_argument("--seeds", default="3,7,11,17,29,43,101")
    args = ap.parse_args()

    seeds = [int(x.strip()) for x in args.seeds.split(",") if x.strip()]
    rows = [run_seed(s) for s in seeds]
    report = {
        "schema_version": 1,
        "novelty_claim": "NONE",
        "biological_model_fit": False,
        "identity": "Q_i[A_T(M_i^a H)-M_i^a(A_T H)] = Q_i[A_T(M_i^a H)-A_T(H)]",
        "assumption": "M_i^a changes only position i; Q_i removes position i.",
        "seeds": rows,
        "all_equivalent": all(r["equivalent"] for r in rows),
        "all_nontrivial": all(r["nontrivial_signal"] for r in rows),
        "max_abs_error_across_seeds": max(r["max_abs_equivalence_error"] for r in rows),
        "decision": "REJECT_V11B_AS_DISTINCT_OPERATOR" if all(r["equivalent"] for r in rows) else "IDENTITY_CHECK_FAILED",
        "interpretation": [
            "After removing the intervened site, the V11b composition defect is exactly the target-conditioned off-site finite-difference perturbation field.",
            "The commutator notation does not create a distinct operator class in this construction.",
            "This is a mathematical equivalence check only; it uses no protein labels and no model fitting."
        ],
    }

    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps(report, indent=2, sort_keys=True))
    if not report["all_equivalent"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
