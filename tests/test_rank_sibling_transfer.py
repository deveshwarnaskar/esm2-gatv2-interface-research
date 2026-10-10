import importlib.util
from pathlib import Path

import numpy as np
import pytest
from scipy.stats import spearmanr

from interface_esm.rank_sibling_transfer import percentile_ranks, rank_profiles, transfer_candidates, transfer_rank_landscape
from interface_esm.sequence_anchored_transfer import transfer_landscape


def runner():
    p = Path(__file__).resolve().parents[1] / "research/rank_transfer_20261010/run.py"
    spec = importlib.util.spec_from_file_location("test_rank_runner", p)
    obj = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj


def test_average_ties_and_constant_midrank():
    np.testing.assert_allclose(percentile_ranks([0, 2, 2, 9]), [.125, .5, .5, .875])
    np.testing.assert_allclose(percentile_ranks([3, 3, 3]), [.5, .5, .5])


def test_source_specific_monotone_readout_invariance():
    x = np.array([[1., 4., 2., 3.], [-4., -1., -3., -2.], [.2, .5, .1, .3]])
    cal, y, d = [0, 1, 2], [5., 3., 1.], [.1, .4, .8]
    p, w = transfer_rank_landscape(x, cal, y, d, tau=.1, beta=2)
    transformed = np.vstack((np.exp(x[0]), x[1] ** 3, x[2] * 100 + 300))
    q, z = transfer_rank_landscape(transformed, cal, np.exp(y), d, tau=.1, beta=2)
    np.testing.assert_array_equal(p, q)
    np.testing.assert_array_equal(w, z)


def test_local_ranks_do_not_mix_position_scales():
    x = [[100, 102, 101, -10, -30, -20], [5, 6, 7, 8, 9, 10]]
    r = rank_profiles(x, [[0, 1, 2], [3, 4, 5]])
    np.testing.assert_allclose(r[0], [1/6, 5/6, .5, 5/6, 1/6, .5])
    altered = np.asarray(x, float)
    altered[:, :3] = np.exp(altered[:, :3] / 100)
    np.testing.assert_array_equal(r, rank_profiles(altered, [[0, 1, 2], [3, 4, 5]]))


def test_raw_raw_matches_independent_literal_operator():
    x = [[1, 2, 3, 7], [4, 3, 2, 1], [-2, -1, 0, 1]]
    candidates = [(0.1, 0), (1, 4), (100, 16)]
    p, weights = transfer_candidates(x, [0, 2], [2, 4], [.1, .3, .8], candidates,
                                     rank_calibration=False, rank_aggregation=False)
    for i, (tau, beta) in enumerate(candidates):
        q, w = transfer_landscape(x, [0, 2], [2, 4], [.1, .3, .8], tau=tau, beta=beta)
        np.testing.assert_allclose(p[i], q, atol=1e-14)
        np.testing.assert_allclose(weights[i], w, atol=1e-14)


def test_borda_is_not_a_monotone_postprocessing_of_raw_mixture():
    x = [[0, 100, 101], [3, 0, 2]]
    raw, _ = transfer_candidates(x, [0, 1], [0, 1], [0, 0], [(1e20, 0)],
                                 rank_calibration=False, rank_aggregation=False)
    ranked, _ = transfer_candidates(x, [0, 1], [0, 1], [0, 0], [(1e20, 0)],
                                    rank_calibration=False, rank_aggregation=True)
    assert raw[0, 0] < raw[0, 1]
    assert ranked[0, 0] > ranked[0, 1]


@pytest.mark.parametrize("groups", [[[0, 1], [1, 2, 3]], [[0, 1]], [[0, 1], [2, 4]], [[0., 1.], [2., 3.]]])
def test_invalid_rank_partition_rejected(groups):
    with pytest.raises(ValueError):
        rank_profiles([[1, 2, 3, 4]], groups)


@pytest.mark.parametrize("indices,y", [([0, 0], [1, 2]), ([0.1, 1.], [1, 2]), ([0, 3], [1, 2]), ([0, 1], [1]), ([0, 1], [1, float("nan")])])
def test_bad_calibration_access_rejected(indices, y):
    with pytest.raises(ValueError):
        transfer_rank_landscape([[1, 2, 3]], indices, y, [0], tau=.1, beta=0)


def test_no_target_query_parameter_accepted():
    with pytest.raises(TypeError):
        transfer_rank_landscape([[1, 2, 3]], [0, 1], [1, 2], [0], tau=.1, beta=0,
                                target_query=[3])


def test_stable_extreme_logits_and_normalized_weights():
    p, w = transfer_rank_landscape([[1, 2, 3], [3, 2, 1]], [0, 1], [2, 1], [0, 1], tau=1e-10, beta=1e6)
    assert np.isfinite(p).all()
    assert np.isfinite(w).all()
    assert w.sum() == pytest.approx(1)
    assert np.all((p > 0) & (p < 1))


def test_vectorized_rank_metric_matches_external_reference_and_constants():
    r = runner()
    obs = np.array([1, 2, 2, 5, 4.])
    preds = np.array([[5, 3, 3, 1, 0], [1, 2, 3, 4, 5], [1, 1, 1, 1, 1.]])
    scores = r.batch_spearman(obs, preds)
    for i in range(2):
        assert scores[i] == pytest.approx(spearmanr(obs, preds[i]).statistic, abs=1e-14)
    assert scores[2] == 0


def test_partner_bootstrap_keeps_partner_unit():
    r = runner()
    b = r.bootstrap([-.2, -.2, .3, .3])
    assert b["mean"] == pytest.approx(.05)
    assert b["ci95"][0] < 0 < b["ci95"][1]
    assert b["unit"] == "held-out partner"


def test_inner_choice_never_reads_outer_held_query():
    r = runner()
    rng = np.random.default_rng(73)
    y = rng.normal(size=(5, 20))
    d = np.zeros((5, 5))
    first = r.choose_all("JUN", y, d, [0, 1, 2, 3], None)
    changed = y.copy()
    changed[4] = rng.normal(size=20) * 1e6
    assert first == r.choose_all("JUN", changed, d, [0, 1, 2, 3], None)
