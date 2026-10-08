#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path
import numpy as np


def double_center(s):
    return s - s.mean(1, keepdims=True) - s.mean(0, keepdims=True) + s.mean()


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--output", required=True)
    p.add_argument("--seed", type=int, default=1515)
    a = p.parse_args()
    rng = np.random.default_rng(a.seed)
    max_diag_gap = 0.0
    max_sign_flip_error = 0.0
    witnesses = []
    for _ in range(20):
        s = rng.normal(size=(2, 2))
        c = double_center(s)
        gap = abs(float(c[0, 0] - c[1, 1]))
        max_diag_gap = max(max_diag_gap, gap)
        swapped = double_center(s[[1, 0]])
        # The observed-diagonal mean changes sign under swapping the target rows.
        e = float(np.diag(c).mean())
        e_swap = float(np.diag(swapped).mean())
        max_sign_flip_error = max(max_sign_flip_error, abs(e + e_swap))
        witnesses.append({"raw": s.tolist(), "centered": c.tolist(), "diag_gap": gap,
                          "assignment_evidence": e, "swapped_evidence": e_swap})
    out = {
        "schema_version": 1,
        "seed": a.seed,
        "max_centered_diagonal_gap": max_diag_gap,
        "max_assignment_sign_flip_error": max_sign_flip_error,
        "all_two_edge_centered_diagonals_equal": max_diag_gap < 1e-12,
        "assignment_scalar_can_still_flip_sign": max_sign_flip_error < 1e-12,
        "decision": "V15_DIAGONAL_SOFTMAX_HAS_TWO_EDGE_BLINDNESS",
        "explanation": (
            "For any 2x2 matrix, exact row/column centering yields [[d,-d],[-d,d]]. "
            "The observed diagonal entries are equal, so a softmax over that diagonal is exactly uniform. "
            "The scalar observed-assignment contrast d remains nonzero and flips sign under the only swap, "
            "so it can be used by a different architecture without losing the two-edge signal."
        ),
        "novelty_claim": "NONE",
        "biological_model_fit": False,
        "witnesses": witnesses[:3],
    }
    Path(a.output).parent.mkdir(parents=True, exist_ok=True)
    Path(a.output).write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps({k: out[k] for k in (
        "max_centered_diagonal_gap", "max_assignment_sign_flip_error", "decision")}, indent=2))
    if not out["all_two_edge_centered_diagonals_equal"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
