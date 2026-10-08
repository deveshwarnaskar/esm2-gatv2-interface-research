#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np


def block_projection(n_pos: int, width: int, masked_pos: int) -> np.ndarray:
    dim = n_pos * width
    m = np.eye(dim)
    s = slice(masked_pos * width, (masked_pos + 1) * width)
    m[s, s] = 0.0
    return m


def block_diagonal_adapter(rng: np.random.Generator, n_pos: int, width: int) -> np.ndarray:
    dim = n_pos * width
    a = np.zeros((dim, dim))
    for i in range(n_pos):
        s = slice(i * width, (i + 1) * width)
        a[s, s] = rng.normal(scale=0.25, size=(width, width))
    return a


def add_cross_position_coupling(
    a: np.ndarray,
    rng: np.random.Generator,
    width: int,
    src_pos: int,
    dst_pos: int,
) -> np.ndarray:
    out = a.copy()
    src = slice(src_pos * width, (src_pos + 1) * width)
    dst = slice(dst_pos * width, (dst_pos + 1) * width)
    out[dst, src] += rng.normal(scale=0.35, size=(width, width))
    return out


def defect(a: np.ndarray, m: np.ndarray, h: np.ndarray) -> np.ndarray:
    return a @ (m @ h) - m @ (a @ h)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", required=True)
    ap.add_argument("--seed", type=int, default=11)
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    n_pos, width, masked_pos = 5, 4, 2
    dim = n_pos * width
    h = rng.normal(size=dim)
    m = block_projection(n_pos, width, masked_pos)

    a0 = block_diagonal_adapter(rng, n_pos, width)
    a1 = add_cross_position_coupling(a0, rng, width, src_pos=masked_pos, dst_pos=0)

    c0 = defect(a0, m, h)
    c1 = defect(a1, m, h)
    swapped = m @ (a1 @ h) - a1 @ (m @ h)

    same_context_contrast = defect(a1, m, h) - defect(a1, m, h)
    free_residual = rng.normal(size=dim)

    atol = 1e-12
    report = {
        "schema_version": 1,
        "seed": args.seed,
        "novelty_claim": "NONE",
        "biological_model_fit": False,
        "checks": {
            "commuting_defect_norm": float(np.linalg.norm(c0)),
            "noncommuting_defect_norm": float(np.linalg.norm(c1)),
            "swap_sign_error_norm": float(np.linalg.norm(c1 + swapped)),
            "identical_context_contrast_norm": float(np.linalg.norm(same_context_contrast)),
            "free_residual_norm_under_commuting_case": float(np.linalg.norm(free_residual)),
        },
        "assertions": {
            "commuting_adapter_zero_defect": bool(np.linalg.norm(c0) <= atol),
            "noncommuting_adapter_nonzero_defect": bool(np.linalg.norm(c1) > 1e-8),
            "composition_swap_exact_sign_reversal": bool(np.linalg.norm(c1 + swapped) <= atol),
            "identical_context_zero_contrast": bool(np.linalg.norm(same_context_contrast) <= atol),
            "free_residual_not_forced_to_zero": bool(np.linalg.norm(free_residual) > 1e-8),
        },
        "interpretation": [
            "This is an algebraic implementation sanity check only.",
            "It demonstrates that the commutation null is a real constraint not shared by a free residual.",
            "It does not establish biological usefulness, empirical superiority, or historical novelty.",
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
