#!/usr/bin/env python3
from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path

import numpy as np


def adapter_message(
    target: np.ndarray,
    geom: np.ndarray,
    wt: np.ndarray,
    wg: np.ndarray,
    b: np.ndarray,
    bias: np.ndarray,
    use_interaction: bool = True,
) -> np.ndarray:
    """Toy shared-weight interface message.

    target: [m, dt]
    geom:   [m, dg]
    wt:     [do, dt]
    wg:     [do, dg]
    b:      [do, dt, dg]
    """
    out = bias.copy()
    out += (target @ wt.T).sum(axis=0)
    out += (geom @ wg.T).sum(axis=0)
    if use_interaction:
        out += np.einsum("kd,ode,ke->o", target, b, geom)
    return out


def all_perm_mean(
    target: np.ndarray,
    geom: np.ndarray,
    wt: np.ndarray,
    wg: np.ndarray,
    b: np.ndarray,
    bias: np.ndarray,
    use_interaction: bool = True,
) -> np.ndarray:
    vals = []
    for p in itertools.permutations(range(target.shape[0])):
        vals.append(
            adapter_message(
                target[np.asarray(p)], geom, wt, wg, b, bias, use_interaction
            )
        )
    return np.mean(vals, axis=0)


def centered_residual(
    target: np.ndarray,
    geom: np.ndarray,
    wt: np.ndarray,
    wg: np.ndarray,
    b: np.ndarray,
    bias: np.ndarray,
    use_interaction: bool = True,
) -> np.ndarray:
    actual = adapter_message(target, geom, wt, wg, b, bias, use_interaction)
    null = all_perm_mean(target, geom, wt, wg, b, bias, use_interaction)
    return actual - null


def closed_form_bilinear_residual(
    target: np.ndarray, geom: np.ndarray, b: np.ndarray
) -> np.ndarray:
    tc = target - target.mean(axis=0, keepdims=True)
    gc = geom - geom.mean(axis=0, keepdims=True)
    return np.einsum("kd,ode,ke->o", tc, b, gc)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", required=True)
    ap.add_argument("--seed", type=int, default=23)
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    m, dt, dg, do = 5, 4, 3, 6
    target = rng.normal(size=(m, dt))
    geom = rng.normal(size=(m, dg))
    wt = rng.normal(scale=0.4, size=(do, dt))
    wg = rng.normal(scale=0.4, size=(do, dg))
    b = rng.normal(scale=0.3, size=(do, dt, dg))
    bias = rng.normal(scale=0.2, size=do)

    # Pure main-effect adapter: target-only + geometry-only + bias.
    r_additive = centered_residual(
        target, geom, wt, wg, b, bias, use_interaction=False
    )

    # Full adapter has the same main effects plus a target-feature x geometry term.
    r_full = centered_residual(
        target, geom, wt, wg, b, bias, use_interaction=True
    )
    r_closed = closed_form_bilinear_residual(target, geom, b)

    # The residual must average to zero over the whole registration orbit.
    orbit_residuals = []
    for p in itertools.permutations(range(m)):
        tp = target[np.asarray(p)]
        orbit_residuals.append(
            centered_residual(tp, geom, wt, wg, b, bias, use_interaction=True)
        )
    orbit_mean = np.mean(orbit_residuals, axis=0)

    # Deliberately change the registration while holding both feature multisets fixed.
    p_alt = np.array([1, 0, 2, 4, 3])
    r_alt = centered_residual(
        target[p_alt], geom, wt, wg, b, bias, use_interaction=True
    )

    # A conventional unconstrained target head can be nonzero even with geometry removed.
    target_only_head = bias + (target @ wt.T).sum(axis=0)

    report = {
        "schema_version": 1,
        "seed": args.seed,
        "novelty_claim": "NONE",
        "biological_model_fit": False,
        "mechanism": "registration-centered shared-weight interface adapter",
        "null": "exact mean over all target-feature permutations across fixed geometry slots",
        "checks": {
            "additive_residual_norm": float(np.linalg.norm(r_additive)),
            "interaction_residual_norm": float(np.linalg.norm(r_full)),
            "closed_form_error_norm": float(np.linalg.norm(r_full - r_closed)),
            "orbit_mean_residual_norm": float(np.linalg.norm(orbit_mean)),
            "alternate_registration_change_norm": float(np.linalg.norm(r_full - r_alt)),
            "unconstrained_target_only_head_norm": float(np.linalg.norm(target_only_head)),
        },
        "assertions": {
            "target_and_geometry_main_effects_cancel": bool(
                np.linalg.norm(r_additive) <= 1e-12
            ),
            "joint_target_geometry_registration_can_survive": bool(
                np.linalg.norm(r_full) > 1e-8
            ),
            "bilinear_case_equals_centered_cross_covariance": bool(
                np.linalg.norm(r_full - r_closed) <= 1e-12
            ),
            "residual_is_zero_mean_over_null_orbit": bool(
                np.linalg.norm(orbit_mean) <= 1e-12
            ),
            "registration_matters_with_fixed_marginals": bool(
                np.linalg.norm(r_full - r_alt) > 1e-8
            ),
            "ordinary_target_head_is_not_forced_to_obey_null": bool(
                np.linalg.norm(target_only_head) > 1e-8
            ),
        },
        "interpretation": [
            "The architecture-level subtraction removes target-only, geometry-only, and constant main effects in this matched toy setting.",
            "For a bilinear interaction message, the residual is exactly a centered target-feature/geometry cross-covariance term.",
            "Changing only the registration between target features and geometry changes the residual while preserving both marginals.",
            "This is a mathematical sanity check only and is not evidence of biological usefulness or historical novelty."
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
