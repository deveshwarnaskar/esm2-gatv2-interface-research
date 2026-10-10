from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "experiments" / "run_v34_bpsar_jun.py"
spec = importlib.util.spec_from_file_location("v34_bpsar", SCRIPT)
v34 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v34)


def toy_Y(seed: int = 5):
    rng = np.random.default_rng(seed)
    base = rng.normal(size=30)
    task = rng.normal(size=(16, 4))
    load = rng.normal(scale=0.2, size=(4, 30))
    return base[None, :] + task @ load + 0.01 * rng.normal(size=(16, 30))


def test_model_starts_with_zero_correction():
    model = v34.make_model(30, 123)
    out = model(torch.zeros((2, 12)), torch.arange(12), torch.arange(12, 30))
    torch.testing.assert_close(out, torch.zeros_like(out), atol=0.0, rtol=0.0)


def test_fixed_context_geometry():
    Y = toy_Y()
    ctx = v34.fixed_context(Y, range(12), tuple(range(12)))
    assert len(ctx["anchors"]) == 12
    assert len(ctx["eval_idx"]) == 18
    assert ctx["residual"].shape == (12, 30)


def test_training_data_shapes_and_finite():
    Y = toy_Y()
    _, scale = v34.v33.fold_normalization(Y, range(12))
    data = v34.build_training_data(Y, range(12), tuple(range(12)), np.arange(12, 30), scale, (1.0, 0.5))
    support, corr, base, raw = data
    assert support.shape == (12, 12)
    assert corr.shape == base.shape == raw.shape == (12, 18)
    assert all(np.isfinite(x).all() for x in data)


def test_rank_pairs_are_deterministic_and_nonself():
    a1, b1 = v34.rank_pairs(18, 2)
    a2, b2 = v34.rank_pairs(18, 2)
    np.testing.assert_array_equal(a1, a2)
    np.testing.assert_array_equal(b1, b2)
    assert np.all(a1 != b1)
    assert len(a1) == v34.PAIR_COUNT


def test_short_training_is_finite():
    Y = toy_Y()
    model, mu, scale, rec = v34.train_model(
        Y, range(12), tuple(range(12)), np.arange(12, 30), (1.0, 0.5), fold=0, member=0, steps=2
    )
    assert np.isfinite(rec["loss"])
    assert mu.shape == scale.shape == (30,)
    assert isinstance(model, torch.nn.Module)
