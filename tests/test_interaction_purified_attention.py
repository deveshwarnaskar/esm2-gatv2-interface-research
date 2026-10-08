import torch

from interface_esm.adapter import CrossInterfaceAdapter
from interface_esm.graph import InterfaceGraph
from interface_esm.interaction_purified_attention import (
    InteractionPurifiedAttentionAdapter,
    double_center_scores,
)


def make_graph():
    src = torch.tensor([0, 1, 2, 0, 2], dtype=torch.long)
    dst = torch.tensor([0, 0, 0, 1, 1], dtype=torch.long)
    edge_index = torch.stack((src, dst))
    edge_features = torch.randn(5, 4)
    return InterfaceGraph(edge_index, edge_features, n_target=3, n_binder=2)


def copy_cross_weights(source, target):
    target.load_state_dict(source.state_dict())


def test_double_center_annihilates_additive_matrix():
    torch.manual_seed(1)
    f = torch.randn(5)
    q = torch.randn(5)
    s = 0.7 + f[:, None] + q[None, :]
    centered = double_center_scores(s)
    assert torch.allclose(centered, torch.zeros_like(centered), atol=1e-6)


def test_raw_mode_exactly_matches_existing_gatv2_adapter():
    torch.manual_seed(2)
    binder = torch.randn(2, 8)
    target = torch.randn(3, 8)
    graph = make_graph()
    old = CrossInterfaceAdapter(8, edge_dim=4, hidden_dim=6, attention="gatv2")
    raw = InteractionPurifiedAttentionAdapter(8, edge_dim=4, hidden_dim=6, mode="raw")
    copy_cross_weights(old, raw)
    old.gate.data.fill_(0.8)
    raw.gate.data.copy_(old.gate.data)
    assert torch.allclose(old(binder, target, graph), raw(binder, target, graph), atol=1e-7)


def test_modes_are_parameter_identical():
    raw = InteractionPurifiedAttentionAdapter(8, 4, 6, mode="raw")
    centered = InteractionPurifiedAttentionAdapter(8, 4, 6, mode="interaction_centered")
    assert raw.state_dict().keys() == centered.state_dict().keys()
    assert sum(p.numel() for p in raw.parameters()) == sum(p.numel() for p in centered.parameters())


def test_zero_start_is_exact_identity():
    torch.manual_seed(3)
    binder = torch.randn(2, 8)
    target = torch.randn(3, 8)
    graph = make_graph()
    model = InteractionPurifiedAttentionAdapter(8, 4, 6)
    out = model(binder, target, graph)
    assert torch.equal(out, binder)


def test_open_gate_centered_differs_from_raw_on_interaction_witness():
    torch.manual_seed(4)
    binder = torch.randn(2, 8)
    target = torch.randn(3, 8)
    graph = make_graph()
    raw = InteractionPurifiedAttentionAdapter(8, 4, 6, mode="raw")
    centered = InteractionPurifiedAttentionAdapter(8, 4, 6, mode="interaction_centered")
    centered.load_state_dict(raw.state_dict())
    raw.gate.data.fill_(1.0)
    centered.gate.data.fill_(1.0)
    a = raw(binder, target, graph)
    b = centered(binder, target, graph)
    assert not torch.allclose(a, b, atol=1e-6)


def test_joint_edge_reordering_is_invariant():
    torch.manual_seed(5)
    binder = torch.randn(2, 8)
    target = torch.randn(3, 8)
    graph = make_graph()
    model = InteractionPurifiedAttentionAdapter(8, 4, 6)
    model.gate.data.fill_(0.7)
    expected = model(binder, target, graph)
    order = torch.tensor([2, 0, 4, 1, 3])
    moved = InterfaceGraph(
        graph.edge_index[:, order], graph.edge_features[order], graph.n_target, graph.n_binder
    )
    actual = model(binder, target, moved)
    assert torch.allclose(expected, actual, atol=1e-6)


def test_one_edge_neighborhood_still_passes_value():
    torch.manual_seed(6)
    binder = torch.randn(1, 8)
    target = torch.randn(1, 8)
    graph = InterfaceGraph(
        torch.tensor([[0], [0]], dtype=torch.long), torch.randn(1, 4), 1, 1
    )
    raw = InteractionPurifiedAttentionAdapter(8, 4, 6, mode="raw")
    centered = InteractionPurifiedAttentionAdapter(8, 4, 6, mode="interaction_centered")
    centered.load_state_dict(raw.state_dict())
    raw.gate.data.fill_(0.9)
    centered.gate.data.fill_(0.9)
    assert torch.allclose(raw(binder, target, graph), centered(binder, target, graph), atol=1e-7)
    assert not torch.allclose(centered(binder, target, graph), binder)


def test_gate_receives_first_step_gradient():
    torch.manual_seed(7)
    binder = torch.randn(2, 8)
    target = torch.randn(3, 8)
    graph = make_graph()
    model = InteractionPurifiedAttentionAdapter(8, 4, 6)
    loss = model(binder, target, graph).pow(2).sum()
    loss.backward()
    assert model.gate.grad is not None
    assert torch.isfinite(model.gate.grad)
    assert model.gate.grad.abs() > 0
