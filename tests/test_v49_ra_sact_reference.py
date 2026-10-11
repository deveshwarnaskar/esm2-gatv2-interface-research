from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

import v49_ra_sact_reference as ref


def _load_archived_v49():
    path = ROOT / "scripts" / "experiments" / "run_v49_regime_adaptive_selector.py"
    spec = importlib.util.spec_from_file_location("archived_v49_for_reference_test", path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def _fixture():
    rng = np.random.default_rng(20261011)
    base = rng.normal(size=24)
    context = rng.normal(scale=0.25, size=(7, 1))
    interaction = rng.normal(scale=0.15, size=(7, 24))
    Y = base[None, :] + context + interaction
    seqs = [
        "ACDEFGHIKLMNPQRSTVWY",
        "ACDEFGHIKLMNPQRSAVWY",
        "ACDEFGHIKLMNPQRTTVWY",
        "ACDEYGHIKLMNPQRSTVWY",
        "ACDEFGHIKLMNPQRSTAWY",
        "ACDEFGHIKLMNPQKSTVWY",
        "ACDEFGHIKLMNPQRSTVWF",
    ]
    return np.asarray(Y, dtype=np.float64), seqs


def test_reference_sequence_distance_matches_archived():
    archived = _load_archived_v49()
    _, seqs = _fixture()
    labels = [f"s{i}" for i in range(len(seqs))]
    seq_map = dict(zip(labels, seqs))
    old = archived.v36.sequence_distance_matrix(labels, seq_map)
    new = ref.sequence_distance_matrix(seqs)
    np.testing.assert_array_equal(new, old)


def test_reference_acst_context_and_predictions_match_archived():
    archived = _load_archived_v49()
    Y, _ = _fixture()
    src = np.asarray([0, 1, 2, 3, 4, 5], dtype=int)
    target = Y[6]

    old_ctx = archived.v25.simple_context(Y, src)
    new_ctx = ref.build_context(Y, src)
    assert tuple(old_ctx["anchors"]) == tuple(new_ctx["anchors"])
    np.testing.assert_array_equal(old_ctx["eval_idx"], new_ctx["eval_idx"])
    np.testing.assert_allclose(old_ctx["mu"], new_ctx["mu"], rtol=0, atol=0)
    np.testing.assert_allclose(old_ctx["residual"], new_ctx["residual"], rtol=0, atol=0)

    for candidate in archived.v25.SIMPLE_CANDIDATES:
        old = archived.v25.predict_simple(candidate, Y, target, old_ctx)
        new = ref.predict_acst((str(candidate[0]), float(candidate[1])), Y, target, new_ctx)
        np.testing.assert_allclose(new, old, rtol=0, atol=1e-12)


def test_reference_sact_predictions_match_archived():
    archived = _load_archived_v49()
    Y, seqs = _fixture()
    labels = [f"s{i}" for i in range(len(seqs))]
    seq_map = dict(zip(labels, seqs))
    seqdist = archived.v36.sequence_distance_matrix(labels, seq_map)
    src = np.asarray([0, 1, 2, 3, 4, 5], dtype=int)
    old_ctx = archived.v25.simple_context(Y, src)
    new_ctx = ref.build_context(Y, src)

    for candidate in archived.v36.CANDIDATES:
        old = archived.v36.predict_sact(candidate, Y, 6, old_ctx, seqdist)
        new = ref.predict_sact_archived_signature(
            (float(candidate[0]), float(candidate[1])), Y, 6, new_ctx, seqdist
        )
        np.testing.assert_allclose(new, old, rtol=0, atol=1e-12)


def test_reference_gate_matches_archived_exactly():
    archived = _load_archived_v49()
    Y, seqs = _fixture()
    seqdist = ref.sequence_distance_matrix(seqs)
    old = archived.mantel_regime_gate(seqdist, Y, seed=314159, permutations=250)
    new = ref.mantel_regime_gate(seqdist, Y, seed=314159, permutations=250)
    assert new == old


def test_reference_selectors_match_archived():
    archived = _load_archived_v49()
    Y, seqs = _fixture()
    train = np.arange(6, dtype=int)
    seqdist = ref.sequence_distance_matrix(seqs)

    old_acst, old_acst_rank = archived.v25.choose_simple(train, Y)
    new_acst, new_acst_rank = ref.choose_acst(train, Y)
    assert new_acst == (str(old_acst[0]), float(old_acst[1]))
    assert len(new_acst_rank) == len(old_acst_rank)
    for new_row, old_row in zip(new_acst_rank, old_acst_rank):
        assert new_row["kind"] == old_row["kind"]
        assert new_row["parameter"] == old_row["parameter"]
        assert abs(new_row["inner_macro_spearman"] - old_row["inner_macro_spearman"]) < 1e-12

    old_sact, old_sact_rank = archived.v36.choose_sact(train, Y, seqdist)
    new_sact, new_sact_rank = ref.choose_sact(train, Y, seqdist)
    assert new_sact == (float(old_sact[0]), float(old_sact[1]))
    assert len(new_sact_rank) == len(old_sact_rank)
    for new_row, old_row in zip(new_sact_rank, old_sact_rank):
        assert new_row["tau"] == old_row["tau"]
        assert new_row["beta"] == old_row["beta"]
        assert abs(new_row["inner_macro_spearman"] - old_row["inner_macro_spearman"]) < 1e-12


def test_source_policy_api_reproduces_archived_outer_prediction():
    archived = _load_archived_v49()
    Y, seqs = _fixture()
    source_Y = Y[:6]
    source_seqs = seqs[:6]
    target = Y[6]

    policy = ref.fit_source_policy(
        source_Y,
        source_seqs,
        gate_seed=271828,
        gate_permutations=250,
    )
    target_calibration = target[np.asarray(policy.anchors, dtype=int)]
    new_pred = ref.predict_unseen_target(policy, source_Y, seqs[6], target_calibration)

    all_seqdist = ref.sequence_distance_matrix(seqs)
    source_idx = np.arange(6, dtype=int)
    old_gate = archived.mantel_regime_gate(
        all_seqdist[np.ix_(source_idx, source_idx)],
        Y[source_idx],
        seed=271828,
        permutations=250,
    )
    old_acst, old_acst_rank = archived.v25.choose_simple(source_idx, Y)
    old_sact, old_sact_rank = archived.v36.choose_sact(source_idx, Y, all_seqdist)
    old_chosen = archived.choose_union(
        old_gate, old_acst, old_acst_rank, old_sact, old_sact_rank
    )
    old_ctx = archived.v25.simple_context(Y, source_idx)
    old_pred = archived.jun_prediction(old_chosen, Y, 6, old_ctx, all_seqdist)

    assert policy.gate == old_gate
    assert policy.chosen == old_chosen
    np.testing.assert_allclose(new_pred, old_pred, rtol=0, atol=1e-12)
