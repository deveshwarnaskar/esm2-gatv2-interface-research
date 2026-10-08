import torch

from interface_esm.adapter import CrossInterfaceAdapter
from interface_esm.graph import InterfaceGraph
from interface_esm.registration_evidence_gate import RegistrationEvidenceGatedAdapter


def make_graph():
    src = torch.tensor([0, 1, 2, 0, 2], dtype=torch.long)
    dst = torch.tensor([0, 0, 0, 1, 1], dtype=torch.long)
    return InterfaceGraph(torch.stack((src, dst)), torch.randn(5, 4), 3, 2)


def copy_old_into_v16(old, new):
    for name in ("query", "key", "edge", "score", "value", "edge_value", "output"):
        getattr(new, name).load_state_dict(getattr(old, name).state_dict())
    new.base_gate.data.copy_(old.gate.data)
    new.evidence_gate.data.zero_()


def test_evidence_gate_zero_recovers_existing_gatv2_exactly():
    torch.manual_seed(21)
    binder = torch.randn(2, 8)
    target = torch.randn(3, 8)
    graph = make_graph()
    old = CrossInterfaceAdapter(8, edge_dim=4, hidden_dim=6, attention="gatv2")
    new = RegistrationEvidenceGatedAdapter(8, 4, 6, mode="evidence")
    old.gate.data.fill_(0.63)
    copy_old_into_v16(old, new)
    assert torch.allclose(old(binder, target, graph), new(binder, target, graph), atol=1e-7)


def test_evidence_and_constant_modes_are_parameter_identical():
    a = RegistrationEvidenceGatedAdapter(8, 4, 6, mode="evidence")
    b = RegistrationEvidenceGatedAdapter(8, 4, 6, mode="constant")
    assert a.state_dict().keys() == b.state_dict().keys()
    assert sum(p.numel() for p in a.parameters()) == sum(p.numel() for p in b.parameters())


def test_zero_start_is_exact_identity():
    torch.manual_seed(22)
    binder = torch.randn(2, 8)
    target = torch.randn(3, 8)
    model = RegistrationEvidenceGatedAdapter(8, 4, 6)
    assert torch.equal(model(binder, target, make_graph()), binder)


def test_one_edge_has_zero_evidence_but_ordinary_base_path_survives():
    torch.manual_seed(23)
    binder = torch.randn(1, 8)
    target = torch.randn(1, 8)
    graph = InterfaceGraph(
        torch.tensor([[0], [0]], dtype=torch.long), torch.randn(1, 4), 1, 1
    )
    model = RegistrationEvidenceGatedAdapter(8, 4, 6)
    model.base_gate.data.fill_(0.8)
    model.evidence_gate.data.fill_(0.9)
    rho = model.registration_evidence(binder, target, graph)
    out = model(binder, target, graph)
    assert torch.equal(rho, torch.zeros_like(rho))
    assert not torch.allclose(out, binder)


def test_two_edge_swap_flips_evidence_sign():
    torch.manual_seed(24)
    binder = torch.randn(1, 8)
    target = torch.randn(2, 8)
    edge_features = torch.randn(2, 4)
    graph = InterfaceGraph(
        torch.tensor([[0, 1], [0, 0]], dtype=torch.long), edge_features.clone(), 2, 1
    )
    swapped = InterfaceGraph(
        torch.tensor([[1, 0], [0, 0]], dtype=torch.long), edge_features.clone(), 2, 1
    )
    model = RegistrationEvidenceGatedAdapter(8, 4, 6)
    a = model.registration_evidence(binder, target, graph)[0]
    b = model.registration_evidence(binder, target, swapped)[0]
    assert a.abs() > 1e-6
    assert torch.allclose(a, -b, atol=1e-5)


def test_evidence_path_changes_output_without_removing_base_path():
    torch.manual_seed(25)
    binder = torch.randn(2, 8)
    target = torch.randn(3, 8)
    graph = make_graph()
    candidate = RegistrationEvidenceGatedAdapter(8, 4, 6, mode="evidence")
    control = RegistrationEvidenceGatedAdapter(8, 4, 6, mode="constant")
    control.load_state_dict(candidate.state_dict())
    candidate.base_gate.data.fill_(0.45)
    candidate.evidence_gate.data.fill_(0.7)
    control.load_state_dict(candidate.state_dict())
    a = candidate(binder, target, graph)
    b = control(binder, target, graph)
    assert not torch.allclose(a, b, atol=1e-6)


def test_joint_edge_reordering_is_invariant():
    torch.manual_seed(26)
    binder = torch.randn(2, 8)
    target = torch.randn(3, 8)
    graph = make_graph()
    model = RegistrationEvidenceGatedAdapter(8, 4, 6)
    model.base_gate.data.fill_(0.4)
    model.evidence_gate.data.fill_(-0.5)
    expected = model(binder, target, graph)
    order = torch.tensor([2, 0, 4, 1, 3])
    moved = InterfaceGraph(
        graph.edge_index[:, order], graph.edge_features[order], graph.n_target, graph.n_binder
    )
    actual = model(binder, target, moved)
    assert torch.allclose(expected, actual, atol=1e-6)


def test_both_gates_receive_first_step_gradients_on_interaction_witness():
    torch.manual_seed(27)
    binder = torch.randn(1, 8)
    target = torch.randn(2, 8)
    graph = InterfaceGraph(
        torch.tensor([[0, 1], [0, 0]], dtype=torch.long), torch.randn(2, 4), 2, 1
    )
    model = RegistrationEvidenceGatedAdapter(8, 4, 6)
    rho = model.registration_evidence(binder, target, graph)[0]
    assert rho.abs() > 1e-6
    loss = model(binder, target, graph).pow(2).sum()
    loss.backward()
    assert model.base_gate.grad is not None and model.base_gate.grad.abs() > 0
    assert model.evidence_gate.grad is not None and model.evidence_gate.grad.abs() > 0
