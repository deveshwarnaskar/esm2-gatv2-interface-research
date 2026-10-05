import torch

from interface_esm.baselines import AA_ORDER
from interface_esm.successor_pilot import (
    build_design_graph,
    deterministic_target_null,
    mechanism_pilot_loss,
    target_one_hot,
)


def test_target_null_is_deterministic_and_composition_preserving():
    sequence = "ACDEFGHIKLMNPQRSTVWY" * 2
    first = deterministic_target_null(sequence, "dockground_set2:1abc")
    second = deterministic_target_null(sequence, "dockground_set2:1abc")
    assert first == second
    assert first != sequence
    assert sorted(first) == sorted(sequence)


def test_target_one_hot_uses_repository_amino_acid_order():
    features = target_one_hot("AC")
    assert features.shape == (2, 20)
    assert features[0, AA_ORDER.index("A")] == 1
    assert features[1, AA_ORDER.index("C")] == 1
    assert features.sum() == 2


def test_design_graph_reindexes_receivers_to_design_positions():
    target = torch.tensor([[0.0, 0.0, 0.0], [20.0, 0.0, 0.0]])
    binder = torch.tensor([
        [50.0, 0.0, 0.0],
        [3.0, 0.0, 0.0],
        [60.0, 0.0, 0.0],
        [20.0, 3.0, 0.0],
    ])
    graph = build_design_graph(target, binder, torch.tensor([1, 3]))
    assert graph.n_target == 2
    assert graph.n_binder == 2
    assert {tuple(x) for x in graph.edge_index.t().tolist()} == {(0, 0), (1, 1)}


def test_counterfactual_arm_rewards_native_pose_and_target_identity():
    base = torch.zeros(2, 20)
    tokens = torch.tensor([3, 5], dtype=torch.long)
    native = base.clone()
    wrong = base.clone()
    null = base.clone()
    native[0, 3] = 2.0
    native[1, 5] = 2.0
    wrong[0, 3] = 0.1
    wrong[1, 5] = 0.1
    null[0, 3] = 0.2
    null[1, 5] = 0.2

    good = mechanism_pilot_loss(
        base, native, wrong, null, tokens, beta_counterfactual=1.0)
    bad = mechanism_pilot_loss(
        base, wrong, native, native, tokens, beta_counterfactual=1.0)

    assert good.counterfactual == 0
    assert good.target_identity == 0
    assert bad.counterfactual > 0
    assert bad.target_identity > 0
    assert good.total < bad.total


def test_no_cf_arm_still_computes_but_does_not_weight_counterfactual_term():
    base = torch.zeros(1, 20)
    tokens = torch.tensor([2], dtype=torch.long)
    native = base.clone()
    wrong = base.clone()
    null = base.clone()
    wrong[0, 2] = 2.0
    loss = mechanism_pilot_loss(
        base, native, wrong, null, tokens,
        beta_counterfactual=0.0,
        target_identity_weight=0.0,
    )
    assert loss.counterfactual > 0
    assert torch.allclose(loss.total, loss.native_ce)
