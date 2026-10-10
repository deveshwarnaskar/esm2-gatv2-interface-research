from __future__ import annotations

import importlib.util
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "experiments" / "run_v30_ccrc_sh3.py"
spec = importlib.util.spec_from_file_location("v30_ccrc", SCRIPT)
v30 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v30)


def synthetic_layout():
    return {p: np.arange(p * 19, (p + 1) * 19, dtype=int) for p in range(58)}


def synthetic_y(seed=7):
    rng = np.random.default_rng(seed)
    base = rng.normal(size=58 * 19)
    latent = rng.normal(size=(8, 3))
    loadings = rng.normal(scale=0.2, size=(3, 58 * 19))
    noise = rng.normal(scale=0.02, size=(8, 58 * 19))
    return base[None, :] + latent @ loadings + noise


def test_candidate_grid_is_frozen_size():
    assert len(v30.CCRC_CANDIDATES) == 35
    assert (0.001, 0.25) in v30.CCRC_CANDIDATES
    assert (1000.0, 2.0) in v30.CCRC_CANDIDATES


def test_context_uses_one_19_mutation_panel_and_52_eval_sites():
    y = synthetic_y()
    layout = synthetic_layout()
    ctx = v30.build_ccrc_context(y, [0, 1, 2, 3, 4, 5], layout)
    assert len(ctx["anchors"]) == 6
    assert len(ctx["cal_flat"]) == 19
    assert len(ctx["eval_sites"]) == 52
    assert ctx["anchors"][0] not in set(ctx["eval_sites"])


def test_ccrc_prediction_is_finite_and_full_length():
    y = synthetic_y()
    layout = synthetic_layout()
    ctx = v30.build_ccrc_context(y, [0, 1, 2, 3, 4, 5], layout)
    pred = v30.predict_ccrc((0.1, 1.0), y[6], ctx)
    assert pred.shape == (58 * 19,)
    assert np.isfinite(pred).all()


def test_gamma_zero_reduces_to_consensus_helper_invariant():
    y = synthetic_y()
    layout = synthetic_layout()
    ctx = v30.build_ccrc_context(y, [0, 1, 2, 3, 4, 5], layout)
    pred = v30.predict_ccrc((1.0, 0.0), y[6], ctx)
    np.testing.assert_allclose(pred, ctx["mu"], atol=1e-12, rtol=0.0)


def test_inner_score_is_finite():
    y = synthetic_y()
    layout = synthetic_layout()
    score = v30.inner_score_ccrc((1.0, 1.0), [0, 1, 2, 3, 4, 5], y, layout)
    assert np.isfinite(score)
