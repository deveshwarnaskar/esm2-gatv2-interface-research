from __future__ import annotations

import importlib.util
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "experiments" / "run_v24_jun_llrc_independent_replication.py"
spec = importlib.util.spec_from_file_location("v24_jun", SCRIPT)
v24 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v24)


def test_frozen_calibration_budget():
    assert v24.ANCHORS == 12
    assert v24.RANKS == (1, 2, 3, 4, 5)


def test_context_has_12_anchors_and_282_eval_features():
    rg = np.random.default_rng(1)
    Y = rg.normal(size=(52, 294))
    ctx = v24.build_context(Y, range(43))
    assert len(ctx["anchors"]) == 12
    assert len(ctx["eval_idx"]) == 282
    assert not (set(ctx["anchors"]) & set(ctx["eval_idx"].tolist()))


def test_llrc_ignores_non_anchor_held_values():
    rg = np.random.default_rng(2)
    Y = rg.normal(size=(52, 294))
    ctx = v24.build_context(Y, range(43))
    held = Y[43].copy()
    pred1 = v24.predict(("LLRC", 3, 0.1), ctx, held)
    changed = held.copy()
    changed[ctx["eval_idx"]] += 999.0
    pred2 = v24.predict(("LLRC", 3, 0.1), ctx, changed)
    assert np.allclose(pred1, pred2)


def test_consensus_prediction_is_context_mean():
    rg = np.random.default_rng(3)
    Y = rg.normal(size=(52, 294))
    ctx = v24.build_context(Y, range(43))
    got = v24.predict(("CONSENSUS", 0, 0.0), ctx, Y[43])
    assert np.allclose(got, ctx["mu"])


def test_bootstrap_requires_52_targets():
    try:
        v24.bootstrap(np.zeros(51))
    except ValueError:
        pass
    else:
        raise AssertionError("expected shape guard")
