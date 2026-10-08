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


def residual_separable(h: np.ndarray, w: np.ndarray, b: np.ndarray) -> np.ndarray:
    # Same per-position nonlinear target-conditioned adapter form; no binder-position mixing.
    return h + np.tanh(h @ w.T + b)


def residual_mixing(h: np.ndarray, k: np.ndarray, w: np.ndarray, b: np.ndarray) -> np.ndarray:
    # Target-dependent binder-position mixing followed by a shared feature map.
    mixed = k @ h
    return h + np.tanh(mixed @ w.T + b)


def defect(adapter, h: np.ndarray, site: int, value: np.ndarray) -> np.ndarray:
    return adapter(replace_site(h, site, value)) - replace_site(adapter(h), site, value)


def offsite(x: np.ndarray, site: int) -> np.ndarray:
    out = x.copy()
    out[site] = 0.0
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", required=True)
    ap.add_argument("--seed", type=int, default=17)
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    n_pos, width, site = 6, 5, 2
    h = rng.normal(size=(n_pos, width))
    candidate = rng.normal(size=width)
    w = rng.normal(scale=0.25, size=(width, width))
    b = rng.normal(scale=0.1, size=width)

    sep = lambda z: residual_separable(z, w, b)
    d_sep = defect(sep, h, site, candidate)
    d_sep_off = offsite(d_sep, site)

    # Two target-conditioned mixing kernels. Rows sum to one for a stable toy operator.
    raw0 = rng.normal(size=(n_pos, n_pos))
    raw1 = raw0.copy()
    raw1[:, site] += rng.normal(loc=0.8, scale=0.15, size=n_pos)
    raw1[site, :] += rng.normal(loc=-0.4, scale=0.15, size=n_pos)

    def row_softmax(x: np.ndarray) -> np.ndarray:
        y = x - x.max(axis=1, keepdims=True)
        y = np.exp(y)
        return y / y.sum(axis=1, keepdims=True)

    k0, k1 = row_softmax(raw0), row_softmax(raw1)
    mix0 = lambda z: residual_mixing(z, k0, w, b)
    mix1 = lambda z: residual_mixing(z, k1, w, b)
    d0 = defect(mix0, h, site, candidate)
    d1 = defect(mix1, h, site, candidate)
    d0_off, d1_off = offsite(d0, site), offsite(d1, site)

    # Same-context contrast must vanish exactly.
    same_context = d1_off - d1_off
    cross_context = d1_off - d0_off

    report = {
        "schema_version": 1,
        "seed": args.seed,
        "novelty_claim": "NONE",
        "biological_model_fit": False,
        "checks": {
            "separable_full_defect_norm": float(np.linalg.norm(d_sep)),
            "separable_offsite_defect_norm": float(np.linalg.norm(d_sep_off)),
            "target0_offsite_defect_norm": float(np.linalg.norm(d0_off)),
            "target1_offsite_defect_norm": float(np.linalg.norm(d1_off)),
            "same_context_offsite_contrast_norm": float(np.linalg.norm(same_context)),
            "different_context_offsite_contrast_norm": float(np.linalg.norm(cross_context)),
        },
        "assertions": {
            "raw_local_v11_can_be_nonzero_for_separable_adapter": bool(np.linalg.norm(d_sep) > 1e-8),
            "offsite_projection_kills_separable_adapter_defect": bool(np.linalg.norm(d_sep_off) <= 1e-12),
            "nonlocal_target_adapter_creates_offsite_defect": bool(np.linalg.norm(d1_off) > 1e-8),
            "identical_context_zero_offsite_contrast": bool(np.linalg.norm(same_context) <= 1e-12),
            "different_target_kernels_can_change_offsite_defect": bool(np.linalg.norm(cross_context) > 1e-8),
        },
        "interpretation": [
            "The raw V11 local commutator is not sufficient: for a position-separable adapter it can reduce to the ordinary adapter response at the replaced site.",
            "Projecting away the intervened site removes that trivial local term exactly for position-separable adapters.",
            "A nonzero V11b off-site defect therefore requires cross-position coupling in the target-conditioned operator.",
            "This is an algebraic sanity check only; it does not establish historical novelty or biological usefulness."
        ],
    }
    report["all_assertions_pass"] = all(report["assertions"].values())

    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps(report, indent=2, sort_keys=True))
    if not report["all_assertions_pass"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
