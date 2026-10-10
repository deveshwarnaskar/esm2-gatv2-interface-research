from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import torch

SCRIPT = Path(__file__).parents[1] / "scripts" / "experiments" / "run_v19_reference_kernel_sh3_myo3_confirmation.py"
spec = importlib.util.spec_from_file_location("v19_sh3_confirm", SCRIPT)
mod = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(mod)


def test_frozen_partner_folds_are_disjoint_and_complete():
    seen = []
    for fold in range(4):
        assert len(mod.FOLDS[fold]) == 2
        seen.extend(mod.FOLDS[fold])
    assert sorted(seen) == sorted(mod.TARGETS)
    assert len(set(seen)) == 8


def test_ordered_kernel_zero_diagonal_and_identity():
    torch.manual_seed(7)
    model = mod.OrderedKernel()
    x = torch.randn(5, 22)
    w = torch.tensor([0, 3, 7, 12, 19])
    q = model.row_scores(x, w)
    assert q.shape == (5, 20)
    assert torch.equal(q.gather(1, w[:, None]), torch.zeros(5, 1))
    prior = torch.randn(5, 20)
    logk = torch.log_softmax(prior + q, 1)
    m = (w + 5) % 20
    got = logk.gather(1, m[:, None]).squeeze(1) - logk.gather(1, w[:, None]).squeeze(1)
    expected = (
        prior.gather(1, m[:, None]).squeeze(1)
        - prior.gather(1, w[:, None]).squeeze(1)
        + q.gather(1, m[:, None]).squeeze(1)
    )
    assert torch.allclose(got, expected, atol=1e-6, rtol=0)
    assert torch.allclose(torch.softmax(prior + q, 1).sum(1), torch.ones(5), atol=1e-6, rtol=0)


def test_pca_is_deterministic_and_outcome_free_shape():
    rng = np.random.default_rng(4)
    x = rng.normal(size=(59, 320)).astype(np.float32)
    a = mod.deterministic_pca(x, 16, 123)
    b = mod.deterministic_pca(x, 16, 123)
    assert a.shape == (59, 16)
    assert np.array_equal(a, b)
    assert np.isfinite(a).all()


def test_panel_metrics_candidate_ranking():
    obs = np.arange(19, dtype=float)
    pred = obs.copy()
    m = mod.panel_metrics(obs, pred)
    assert m["spearman"] == 1.0
    assert m["centered_rmse"] == 0.0
    assert m["top1"] == 1.0
    assert m["top3"] == 1.0


def test_stratified_bootstrap_constant_matrix():
    x = np.full((8, 59), 0.25)
    out = mod.stratified_bootstrap(x, repeats=100, seed=9)
    assert out["mean"] == 0.25
    assert out["ci95"] == [0.25, 0.25]
