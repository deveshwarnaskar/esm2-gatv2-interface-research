import numpy as np
import pytest
from interface_esm.acst import TransferExpert, predict_profile, rank_probe_groups
from interface_esm.collaborative_completion import fit_source_factors, fold_in_profile


def test_full_span_fold_in_equals_source_ridge():
    rng = np.random.default_rng(703)
    for sources in (3, 5, 8):
        x = rng.normal(size=(sources, 120))
        idx = np.arange(19)
        y = rng.normal(size=19)
        mu, z = fit_source_factors(x)
        for lam in (0.01, 0.1, 1, 10, 100):
            actual = fold_in_profile(mu, z, idx, y, lam)
            expected = predict_profile(x, y, idx, TransferExpert('FULL_RIDGE', lam))
            np.testing.assert_allclose(actual, expected, atol=1e-10, rtol=1e-10)


def test_queries_cannot_influence_fold_in_or_calibration_selection():
    x = np.arange(240, dtype=float).reshape(4, 60) ** 1.2
    groups = [np.arange(i, i + 20) for i in range(0, 60, 20)]
    selected = rank_probe_groups(x, groups)[0]
    idx = groups[selected]
    full_target = np.arange(60, dtype=float)
    mu, z = fit_source_factors(x, rank=1)
    pred = fold_in_profile(mu, z, idx, full_target[idx], 1.0)
    full_target[np.setdiff1d(np.arange(60), idx)] = 1e9
    np.testing.assert_array_equal(pred, fold_in_profile(mu, z, idx, full_target[idx], 1.0))


def test_rank_and_input_edge_cases():
    x = np.ones((4, 60))
    mu, z = fit_source_factors(x, 2)
    assert z.shape == (0, 60)
    np.testing.assert_array_equal(fold_in_profile(mu, z, [0, 1], [3, 4], 1), mu)
    with pytest.raises(ValueError):
        fit_source_factors(x, -1)
    with pytest.raises(ValueError):
        fold_in_profile(mu, z, [0, 0], [1, 2], 1)
    with pytest.raises(ValueError):
        fold_in_profile(mu, z, [0, 1], [np.nan, 2], 1)
