from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
PATH = ROOT / "scripts/experiments/run_v38_eact_pard3_runtime.py"
spec = importlib.util.spec_from_file_location("v38eact", PATH)
m = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(m)


def test_context_sequences_match_source_zero_based_labels():
    wt = "MANVEKMSVAVTPQQAAVMREAVEAGEYATASEIVREAVRDWLAKRELRHDDIRRLRQLWDEGKASGRPEPVDFDALRKEARQKLTEVPPNGR"
    seqs = m.build_context_sequences(wt)
    assert set(seqs) == set(m.v29.CONTEXTS)
    for label, seq in seqs.items():
        pos = int(label[1:-1])
        assert len(seq) == len(wt)
        assert wt[pos] == label[0]
        assert seq[pos] == label[-1]
        assert sum(a != b for a, b in zip(wt, seq)) == 1


def test_cosine_distance_is_zero_on_self_and_symmetric():
    d = np.eye(3, dtype=float)
    assert m.cosine_distances(0, [0], d)[0] == 0.0
    assert m.cosine_distances(0, [1], d)[0] == m.cosine_distances(1, [0], d)[0]


def test_ridge_penalty_increases_with_sequence_distance():
    dist = np.asarray([0.0, 0.5, 1.0])
    p = m.ridge_penalties(10.0, 2.0, dist)
    assert np.all(np.diff(p) > 0)
    np.testing.assert_allclose(m.ridge_penalties(10.0, 0.0, dist), 10.0)


def test_esm_ridge_beta_zero_matches_standard_full_ridge():
    rng = np.random.default_rng(7)
    source = rng.normal(size=(5, 20))
    target = rng.normal(size=20)
    cal = np.asarray([0, 3, 6, 9, 12, 15, 18])
    dist = np.linspace(0.0, 1.0, len(source))
    got = m.predict_esm_ridge(source, target[cal], cal, dist, 100.0, 0.0)
    expected = m.v.predict_profile(source, target[cal], cal, m.v.TransferExpert("FULL_RIDGE", 100.0))
    np.testing.assert_allclose(got, expected, rtol=1e-11, atol=1e-11)


def test_esm_softmax_beta_zero_matches_standard_softmax():
    rng = np.random.default_rng(11)
    source = rng.normal(size=(6, 24))
    target = rng.normal(size=24)
    cal = np.asarray([1, 4, 8, 13, 19, 22])
    dist = np.linspace(0.0, 1.0, len(source))
    got = m.predict_esm_softmax(source, target[cal], cal, dist, 10.0, 0.0)
    expected = m.v.predict_profile(source, target[cal], cal, m.v.TransferExpert("SOFTMAX", 10.0))
    np.testing.assert_allclose(got, expected, rtol=1e-11, atol=1e-11)


def test_candidate_family_is_conservative_and_contains_sequence_models():
    c = m.candidate_family()
    n_base = len(m.v.default_experts())
    assert all(not x["sequence_aware"] for x in c[:n_base])
    assert any(x["kind"] == "ESM_RIDGE" and x["sequence_aware"] for x in c)
    assert any(x["kind"] == "ESM_SOFTMAX" and x["sequence_aware"] for x in c)
    assert all(x.get("beta", 1.0) > 0 for x in c[n_base:])
