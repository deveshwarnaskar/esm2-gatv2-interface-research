import numpy as np
import pytest

from interface_esm.calibration_design import d_optimal_support, spread_support


def test_greedy_matches_direct_logdet_recomputation():
    x = np.random.default_rng(11).normal(size=(6, 24))
    pool = np.arange(3, 24)
    r = x[:, pool] - x[:, pool].mean(axis=0)
    r /= np.sqrt(np.mean(np.sum(r * r, axis=0)))
    a = np.eye(6)
    expected = []
    for _ in range(19):
        remaining = [j for j in range(len(pool)) if int(pool[j]) not in expected]
        k = max(remaining, key=lambda j: np.linalg.slogdet(a + np.outer(r[:, j], r[:, j]))[1])
        expected.append(int(pool[k]))
        a += np.outer(r[:, k], r[:, k])
    np.testing.assert_array_equal(d_optimal_support(x, pool), expected)


def test_source_mean_shift_scale_and_order_invariance():
    x = np.random.default_rng(17).normal(size=(6, 30))
    p = np.arange(30)
    expected = d_optimal_support(x, p)
    np.testing.assert_array_equal(d_optimal_support(-7 * x + np.arange(30)[None], p[::-1]), expected)
    np.testing.assert_array_equal(d_optimal_support(x[::-1], p), expected)


def test_zero_information_and_exact_ties_are_deterministic():
    np.testing.assert_array_equal(d_optimal_support(np.ones((3, 24)), np.arange(24)[::-1]), np.arange(19))
    x = np.tile(np.array([[-1.], [1.]]), (1, 24))
    np.testing.assert_array_equal(d_optimal_support(x, np.arange(24)), np.arange(19))


def test_selection_requires_only_source_and_no_target_argument():
    with pytest.raises(TypeError):
        d_optimal_support(np.ones((3, 24)), np.arange(24), target_query=np.ones(24))


def test_spread_budget_and_all_six_positions():
    x = np.random.default_rng(42).normal(size=(6, 114))
    groups = [np.arange(i * 19, (i + 1) * 19) for i in range(6)]
    s = spread_support(x, groups)
    assert len(set(s)) == 19
    assert [sum(int(v) // 19 == i for v in s) for i in range(6)] == [4, 3, 3, 3, 3, 3]
    for i, g in enumerate(groups):
        assert s[i] == g[np.argmax(np.var(x[:, g], axis=0))]


@pytest.mark.parametrize("pool,budget", [([0, 0], 1), ([-1, 1], 1), ([0., 1.], 1), ([0, 1], 3), ([0, 1], True)])
def test_invalid_support(pool, budget):
    with pytest.raises(ValueError):
        d_optimal_support(np.ones((3, 24)), pool, budget)


def test_invalid_landscape_and_overlapping_spread_groups():
    with pytest.raises(ValueError):
        d_optimal_support(np.full((3, 24), np.nan), np.arange(24))
    with pytest.raises(ValueError):
        spread_support(np.ones((3, 24)), [np.arange(12), np.arange(10, 24)])


def test_nested_selection_ignores_every_outer_held_outcome():
    import importlib.util
    from pathlib import Path
    path = Path(__file__).resolve().parents[1] / "research/calibration_design_20261010/run.py"
    spec = importlib.util.spec_from_file_location("design_test_runner", path)
    runner = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(runner)
    x = np.random.default_rng(3).normal(size=(8, 58 * 19))
    layout = [np.arange(p * 19, (p + 1) * 19) for p in range(58)]
    train = list(range(6))
    before = runner.choose(x, train, layout)
    supports_before = runner.context(x, train, layout)[3]
    changed = x.copy()
    changed[6:] = np.random.default_rng(4).normal(size=changed[6:].shape) * 1e6
    assert runner.choose(changed, train, layout) == before
    for arm, support in runner.context(changed, train, layout)[3].items():
        np.testing.assert_array_equal(support, supports_before[arm])
