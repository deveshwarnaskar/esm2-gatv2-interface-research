from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "experiments" / "run_v31_jun_ccrc.py"
spec = importlib.util.spec_from_file_location("v31_jun_ccrc", SCRIPT)
v31 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v31)


def toy_matrix(seed: int = 7) -> np.ndarray:
    rng = np.random.default_rng(seed)
    base = rng.normal(size=(1, 30))
    latent = rng.normal(size=(18, 3)) @ rng.normal(size=(3, 30))
    return base + 0.2 * latent + 0.01 * rng.normal(size=(18, 30))


def test_frozen_grid_size_and_expected_baselines():
    assert len(v31.CCRC_CANDIDATES) == 35
    assert v31.ACST_EXPECTED == pytest.approx(0.6152611201673314)
    assert v31.LLRC_EXPECTED == pytest.approx(0.6159364592971084)
    assert v31.CONS_EXPECTED == pytest.approx(0.6127009801504468)


def test_context_has_exactly_12_training_only_anchors():
    Y = toy_matrix()
    ctx = v31.build_ccrc_context(Y, range(14))
    assert len(ctx["anchors"]) == 12
    assert len(ctx["eval_idx"]) == 18
    assert not (set(ctx["anchors"]) & set(ctx["eval_idx"].tolist()))
    assert ctx["residual"].shape == (14, 30)


def test_prediction_is_finite_and_full_length():
    Y = toy_matrix()
    ctx = v31.build_ccrc_context(Y, range(14))
    pred = v31.predict_ccrc((0.1, 0.5), Y[14], ctx)
    assert pred.shape == (30,)
    assert np.isfinite(pred).all()


def test_prediction_rejects_nonpositive_regularization():
    Y = toy_matrix()
    ctx = v31.build_ccrc_context(Y, range(14))
    with pytest.raises(ValueError):
        v31.predict_ccrc((0.0, 1.0), Y[14], ctx)


def test_inner_selector_returns_frozen_candidate():
    Y = toy_matrix()
    choice, ranking = v31.choose_ccrc(range(12), Y)
    assert choice in v31.CCRC_CANDIDATES
    assert len(ranking) == len(v31.CCRC_CANDIDATES)
    assert ranking[0]["lambda"] == choice[0]
    assert ranking[0]["gamma"] == choice[1]
