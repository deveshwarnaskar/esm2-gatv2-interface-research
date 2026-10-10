import importlib.util
from pathlib import Path
import numpy as np

path = Path(__file__).parents[1] / 'scripts/experiments/run_acst_hsp90_cf_challenge_20261010.py'
spec = importlib.util.spec_from_file_location('hsp90_challenge', path)
h = importlib.util.module_from_spec(spec)
spec.loader.exec_module(h)


def test_inner_choice_and_support_ignore_outer_target():
    rng = np.random.default_rng(29)
    y = rng.normal(size=(6, 19 * 8))
    train = [1,2,3,4,5]
    expert1, scores1 = h.choose(h.default_experts(), h.contexts_for_training(y, train))
    _, cal1, query1 = h.support(y[train])
    y[0] = rng.normal(size=y.shape[1]) * 1e6
    expert2, scores2 = h.choose(h.default_experts(), h.contexts_for_training(y, train))
    _, cal2, query2 = h.support(y[train])
    assert expert1 == expert2 and scores1 == scores2
    np.testing.assert_array_equal(cal1,cal2)
    np.testing.assert_array_equal(query1,query2)
    assert len(cal1) == 19 and not set(cal1) & set(query1)


def test_constant_panels_are_scored_zero_without_dropping():
    assert h.panel_spearman(np.ones(19), np.arange(19))[0] == 0
    assert h.panel_spearman(np.arange(19), np.arange(19))[0] == 1
    assert h.panel_spearman(np.arange(19), -np.arange(19))[0] == -1
