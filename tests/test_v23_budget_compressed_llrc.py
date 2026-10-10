from __future__ import annotations

import importlib.util
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "experiments" / "run_v23_budget_compressed_llrc.py"
spec = importlib.util.spec_from_file_location("v23_budget", SCRIPT)
v23 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v23)


def synthetic_layout():
    site_to_flat = []
    j = 0
    for _ in range(58):
        site_to_flat.append(np.arange(j, j + 19, dtype=int))
        j += 19
    return site_to_flat


def test_budgets_are_frozen_nested_1_to_6():
    assert v23.BUDGETS == (1, 2, 3, 4, 5, 6)
    assert v23.MAX_ANCHORS == 6


def test_context_always_excludes_six_sites_from_eval():
    rg = np.random.default_rng(1)
    y = rg.normal(size=(8, 58 * 19))
    ctx = v23.build_context_budget(y, [0, 1, 2, 3, 4, 5], synthetic_layout())
    assert len(ctx["anchors"]) == 6
    assert len(ctx["eval_sites"]) == 52
    assert not (set(ctx["anchors"]) & set(ctx["eval_sites"]))


def test_budget_prefix_is_nested():
    rg = np.random.default_rng(2)
    y = rg.normal(size=(8, 58 * 19))
    ctx = v23.build_context_budget(y, [0, 1, 2, 3, 4, 5], synthetic_layout())
    assert tuple(ctx["anchors"][:2]) == tuple(ctx["anchors"][:3])[:2]
    assert tuple(ctx["anchors"][:5]) == tuple(ctx["anchors"][:6])[:5]


def test_llrc_uses_only_requested_budget_panels():
    rg = np.random.default_rng(3)
    y = rg.normal(size=(8, 58 * 19))
    layout = synthetic_layout()
    ctx = v23.build_context_budget(y, [0, 1, 2, 3, 4, 5], layout)
    held = y[6].copy()
    out1 = v23.llrc_landscape_budget(ctx, held, layout, rank=2, lam=0.1, budget=1)
    changed = held.copy()
    for p in ctx["anchors"][1:]:
        changed[layout[p]] += 1000.0
    out1_changed = v23.llrc_landscape_budget(ctx, changed, layout, rank=2, lam=0.1, budget=1)
    assert np.allclose(out1, out1_changed)


def test_near_v22_tolerance_fixed():
    assert v23.NEAR_TOL == 0.005
    assert v23.V22_EXPECTED == 0.7709471997300944
