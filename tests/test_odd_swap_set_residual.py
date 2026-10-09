import torch

from interface_esm.adapter import CrossInterfaceAdapter
from interface_esm.graph import InterfaceGraph
from interface_esm.odd_swap_set_residual import OddSwapSetInterfaceAdapter


def make_graph():
    src = torch.tensor([0, 1, 2, 0, 2], dtype=torch.long)
    dst = torch.tensor([0, 0, 0, 1, 1], dtype=torch.long)
    return InterfaceGraph(torch.stack((src, dst)), torch.randn(5, 4), 3, 2)


def copy_base(old, new):
    for name in ("query", "key", "edge", "score", "value", "edge_value", "output"):
        getattr(new, name).load_state_dict(getattr(old, name).state_dict())
    new.base_gate.data.copy_(old.gate.data)
    new.swap_gate.data.zero_()


def test_swap_gate_zero_recovers_existing_gatv2_exactly():
    torch.manual_seed(41)
    binder = torch.randn(2, 8)
    target = torch.randn(3, 8)
    graph = make_graph()
    old = CrossInterfaceAdapter(8, edge_dim=4, hidden_dim=6, attention="gatv2")
    new = OddSwapSetInterfaceAdapter(8, 4, 6, 5, mode="odd_nonlinear")
    old.gate.data.fill_(0.57)
    copy_base(old, new)
    assert torch.allclose(old(binder, target, graph), new(binder, target, graph), atol=1e-7)


def test_candidate_and_linear_control_parameter_identical():
    a = OddSwapSetInterfaceAdapter(8, 4, 6, 5, mode="odd_nonlinear")
    b = OddSwapSetInterfaceAdapter(8, 4, 6, 5, mode="linear_control")
    assert a.state_dict().keys() == b.state_dict().keys()
    assert sum(p.numel() for p in a.parameters()) == sum(p.numel() for p in b.parameters())


def test_zero_start_is_exact_identity():
    torch.manual_seed(42)
    binder = torch.randn(2, 8)
    target = torch.randn(3, 8)
    model = OddSwapSetInterfaceAdapter(8, 4, 6, 5)
    assert torch.equal(model(binder, target, make_graph()), binder)


def test_additive_pair_tensor_has_zero_swap_hidden():
    torch.manual_seed(43)
    m, h = 4, 6
    c = torch.randn(h)
    f = torch.randn(m, h)
    q = torch.randn(m, h)
    u = c[None, None, :] + f[:, None, :] + q[None, :, :]
    model = OddSwapSetInterfaceAdapter(8, 4, h, 5)
    d = model.second_hidden(u)
    assert torch.allclose(d, torch.zeros_like(d), atol=1e-6)


def test_two_edge_target_swap_flips_odd_vector():
    torch.manual_seed(44)
    model = OddSwapSetInterfaceAdapter(8, 4, 6, 5)
    binder = torch.randn(1, 8)
    target = torch.randn(2, 8)
    edges = torch.randn(2, 4)
    u = model._pair_tensor(binder, target, edges)
    d = model.second_hidden(u)
    swapped = model._pair_tensor(binder, target[[1, 0]], edges)
    ds = model.second_hidden(swapped)
    assert d.norm() > 1e-6
    assert torch.allclose(d, -ds, atol=1e-6)


def test_one_edge_swap_path_zero_but_base_path_survives():
    torch.manual_seed(45)
    binder = torch.randn(1, 8)
    target = torch.randn(1, 8)
    graph = InterfaceGraph(torch.tensor([[0], [0]], dtype=torch.long), torch.randn(1, 4), 1, 1)
    model = OddSwapSetInterfaceAdapter(8, 4, 6, 5)
    pair = model._pair_tensor(binder, target, graph.edge_features)
    assert torch.equal(model.second_hidden(pair), torch.zeros(5))
    model.base_gate.data.fill_(0.8)
    model.swap_gate.data.fill_(0.9)
    assert not torch.allclose(model(binder, target, graph), binder)


def test_joint_edge_reordering_is_invariant():
    torch.manual_seed(46)
    binder = torch.randn(2, 8)
    target = torch.randn(3, 8)
    graph = make_graph()
    model = OddSwapSetInterfaceAdapter(8, 4, 6, 5)
    model.base_gate.data.fill_(0.45)
    model.swap_gate.data.fill_(-0.63)
    expected = model(binder, target, graph)
    order = torch.tensor([2, 0, 4, 1, 3])
    moved = InterfaceGraph(graph.edge_index[:, order], graph.edge_features[order], graph.n_target, graph.n_binder)
    assert torch.allclose(expected, model(binder, target, moved), atol=1e-6)


def test_nonlinear_mode_distinguishes_same_linear_summary():
    torch.manual_seed(47)
    h = 6
    model_nl = OddSwapSetInterfaceAdapter(8, 4, h, 5, mode="odd_nonlinear")
    model_lin = OddSwapSetInterfaceAdapter(8, 4, h, 5, mode="linear_control")
    model_lin.load_state_dict(model_nl.state_dict())
    u1 = torch.randn(3, 3, h)
    u2 = u1.clone()
    shift = torch.randn(h) * 1.8
    u2[0, 1] += shift
    u2[1, 0] += shift
    u2[0, 2] -= shift
    u2[2, 0] -= shift
    a_lin, b_lin = model_lin.second_hidden(u1), model_lin.second_hidden(u2)
    a_nl, b_nl = model_nl.second_hidden(u1), model_nl.second_hidden(u2)
    assert torch.allclose(a_lin, b_lin, atol=1e-6)
    assert not torch.allclose(a_nl, b_nl, atol=1e-4)


def test_both_gates_receive_first_step_gradients():
    torch.manual_seed(48)
    binder = torch.randn(1, 8)
    target = torch.randn(2, 8)
    graph = InterfaceGraph(torch.tensor([[0, 1], [0, 0]], dtype=torch.long), torch.randn(2, 4), 2, 1)
    model = OddSwapSetInterfaceAdapter(8, 4, 6, 5)
    loss = model(binder, target, graph).pow(2).sum()
    loss.backward()
    assert model.base_gate.grad is not None and model.base_gate.grad.abs() > 0
    assert model.swap_gate.grad is not None and model.swap_gate.grad.abs() > 0


def test_contrast_encoder_has_no_bias_preserving_oddness():
    model = OddSwapSetInterfaceAdapter(8, 4, 6, 5)
    assert model.contrast_encode.bias is None
