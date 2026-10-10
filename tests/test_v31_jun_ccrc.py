from __future__ import annotations

import importlib.util
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "experiments" / "run_v31_jun_ccrc.py"
spec = importlib.util.spec_from_file_location("v31_ccrc", SCRIPT)
v31 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v31)


def synthetic_Y(seed=11):
    rng = np.random.default_rng(seed)
    base = rng.normal(size=294)
    latent = rng.normal(size=(52, 5))
    loadings = rng.normal(scale=0.2, size=(5, 294))
    noise = rng.normal(scale=0.02, size=(52, 294))
    return base[None, :] + latent @ loadings + noise


def test_frozen_grid_size():
    assert len(v31.CCRC_CANDIDATES) == 35
    assert (0.001, 0.25) in v31.CCRC_CANDIDATES
    assert (1000.0, 2.0) in v31.CCRC_CANDIDATES


def test_context_has_12_calibration_and_282_eval():
    Y = synthetic_Y()
    ctx = v31.build_ccrc_context(Y, range(43))
    assert len(ctx["anchors"]) == 12
    assert len(ctx["eval_idx"]) == 282
    assert not (set(ctx["anchors"]) & set(ctx["eval_idx"].tolist()))


def test_prediction_shape_and_finiteness():
    Y = synthetic_Y()
    ctx = v31.build_ccrc_context(Y, range(43))
    pred = v31.predict_ccrc((0.1, 1.0), Y[43], ctx)
    assert pred.shape == (294,)
    assert np.isfinite(pred).all()


def test_gamma_zero_is_consensus_helper_invariant():
    Y = synthetic_Y()
    ctx = v31.build_ccrc_context(Y, range(43))
    pred = v31.predict_ccrc((1.0, 0.0), Y[43], ctx)
    np.testing.assert_allclose(pred, ctx["mu"], atol=1e-12, rtol=0.0)


def test_inner_score_is_finite():
    Y = synthetic_Y()
    score = v31.inner_score_ccrc((1.0, 1.0), list(range(12)), Y)
    assert np.isfinite(score)
