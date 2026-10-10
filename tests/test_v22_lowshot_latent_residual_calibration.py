from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "experiments" / "run_v22_lowshot_latent_residual_calibration.py"
spec = importlib.util.spec_from_file_location("v22_llrc", SCRIPT)
v22 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v22)


def test_candidate_grid_and_fallbacks():
    assert v22.CANDIDATES[0][0] == "CONSENSUS"
    assert v22.CANDIDATES[-1][0] == "P0"
    assert len(v22.CANDIDATES) == 77


def test_layout_has_1102_unique_mutations():
    wt = "PKFEAAYDFPGSGSSSELPLKKGDIVFISRDEPSGWSLAKLLDGSKEGWVPTAYMTPYK"
    layout, site_to_flat = v22.build_layout(wt)
    assert len(layout) == 1102
    assert len(site_to_flat) == 58
    assert all(len(x) == 19 for x in site_to_flat)
    assert len(set(layout)) == 1102


def test_anchor_selection_exact_and_deterministic():
    wt = "PKFEAAYDFPGSGSSSELPLKKGDIVFISRDEPSGWSLAKLLDGSKEGWVPTAYMTPYK"
    _, site_to_flat = v22.build_layout(wt)
    y = np.zeros((5, 1102), dtype=float)
    for p, flat in enumerate(site_to_flat):
        y[:, flat] = np.arange(5, dtype=float)[:, None] * (p + 1)
    anchors, scores = v22.select_anchor_sites(y, range(5), site_to_flat)
    assert len(anchors) == 6
    assert anchors == (57, 56, 55, 54, 53, 52)
    assert np.all(np.diff(scores) > 0)


def test_llrc_recovers_rank1_target_from_anchor_data():
    wt = "PKFEAAYDFPGSGSSSELPLKKGDIVFISRDEPSGWSLAKLLDGSKEGWVPTAYMTPYK"
    _, site_to_flat = v22.build_layout(wt)
    base = np.linspace(-1.0, 1.0, 1102)
    direction = np.sin(np.linspace(0.1, 6.0, 1102))
    coeffs = np.array([-2.0, -1.0, 0.5, 1.5, 2.5])
    y = np.stack([base + c * direction for c in coeffs])
    ctx = v22.build_context(y, [0, 1, 2, 3], site_to_flat)
    pred = v22.llrc_landscape(ctx, y[4], rank=1, lam=0.0)
    assert np.corrcoef(pred, y[4])[0, 1] > 0.999


def test_bootstrap_nan_accepts_52_sites_per_target():
    arr = np.full((8, 58), np.nan, dtype=float)
    arr[:, :52] = 0.5
    out = v22.bootstrap_nan(arr, repeats=100, seed=7)
    assert out["mean"] == 0.5
    assert out["ci95"] == [0.5, 0.5]


def test_full20_distribution_normalized():
    p = v22.full20_distribution(np.linspace(-1.0, 1.0, 19), 0, list(range(1, 20)))
    np.testing.assert_allclose(p.sum(), 1.0, atol=1e-12)
    assert np.all(p > 0)
