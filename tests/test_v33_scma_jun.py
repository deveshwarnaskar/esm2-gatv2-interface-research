from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "experiments" / "run_v33_scma_jun.py"
spec = importlib.util.spec_from_file_location("v33_scma", SCRIPT)
v33 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v33)


def toy_Y(seed: int = 3):
    rng = np.random.default_rng(seed)
    base = rng.normal(size=30)
    task = rng.normal(size=(16, 4))
    load = rng.normal(scale=0.2, size=(4, 30))
    return base[None, :] + task @ load + 0.01 * rng.normal(size=(16, 30))


def test_scma_forward_shape_and_finite():
    model = v33.SCMA(30)
    support = torch.zeros((4, 12), dtype=torch.float32)
    anchors = torch.arange(12, dtype=torch.long)
    queries = torch.arange(12, 30, dtype=torch.long)
    out = model(support, anchors, queries)
    assert out.shape == (4, 18)
    assert torch.isfinite(out).all()


def test_fold_normalization_is_positive():
    Y = toy_Y()
    mu, scale = v33.fold_normalization(Y, range(12))
    assert mu.shape == (30,)
    assert scale.shape == (30,)
    assert np.all(scale > 0)


def test_leave_one_out_training_geometry():
    Y = toy_Y()
    _, scale = v33.fold_normalization(Y, range(12))
    support, target = v33.leave_one_out_training_tensors(
        Y, range(12), tuple(range(12)), np.arange(12, 30), scale
    )
    assert support.shape == (12, 12)
    assert target.shape == (12, 18)
    assert np.isfinite(support).all() and np.isfinite(target).all()


def test_short_training_and_prediction_are_finite():
    Y = toy_Y()
    model, mu, scale, rec = v33.train_model(
        Y, range(12), tuple(range(12)), np.arange(12, 30), fold=0, member=0, steps=3
    )
    pred = v33.predict_held(model, Y[12], mu, scale, tuple(range(12)), np.arange(12, 30))
    assert pred.shape == (30,)
    assert np.isfinite(pred).all()
    assert np.isfinite(rec["loss"])


def test_frozen_architecture_constants():
    assert v33.EMBED_DIM == 12
    assert v33.SUPPORT_HIDDEN == 32
    assert v33.ATTN_DIM == 16
    assert v33.DECODER_HIDDEN == 32
    assert v33.STEPS == 500
    assert v33.ENSEMBLE == 3
