from __future__ import annotations
import importlib.util
from pathlib import Path
import numpy as np

P = Path(__file__).resolve().parents[1] / "scripts/experiments/run_v20_aegf_sh3.py"
spec = importlib.util.spec_from_file_location("v20", P)
v = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v)

def test_zscore_center_scale():
    z = v.zscore(np.array([1.0, 2.0, 3.0]))
    assert abs(float(z.mean())) < 1e-12
    assert abs(float(z.std()) - 1.0) < 1e-12

def test_zscore_constant_is_zero():
    assert np.all(v.zscore(np.ones(5)) == 0)

def test_expert_p0_ignores_consensus():
    p0 = np.array([1., 2., 3.])
    c = np.array([3., 1., 2.])
    r = np.array([.1, .2, .3])
    assert np.allclose(v.expert_score("P0", 0, p0, c, r), v.zscore(p0))

def test_consensus_stats_gate_bounded():
    y = np.zeros((58,8,20), dtype=float)
    inds = [0,1,2]
    for t in range(6):
        y[0,t,inds] = [t, 2*t, 3*t]
    c, var, r = v.consensus_stats(y, 0, list(range(6)), inds)
    assert c.shape == var.shape == r.shape == (3,)
    assert np.all((r > 0) & (r <= 1))

def test_candidate_family_frozen():
    assert ("P0", 0.0) in v.CANDIDATES
    assert ("CONSENSUS", 0.0) in v.CANDIDATES
    assert ("VAR_GATED", 1.0) in v.CANDIDATES
    assert ("UNGATED", 4.0) in v.CANDIDATES
    assert len(v.CANDIDATES) == 14
