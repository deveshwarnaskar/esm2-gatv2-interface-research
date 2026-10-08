import torch

from interface_esm.graph import InterfaceGraph
from interface_esm.triadic_logits import (
    TriadicRegistrationLogitAdapter,
    TriadicLogitESM,
    three_way_center,
)


def test_three_way_center_annihilates_all_lower_order_terms():
    torch.manual_seed(140)
    A, M = 20, 4
    a = torch.randn(A, 1, 1)
    t = torch.randn(1, M, 1)
    g = torch.randn(1, 1, M)
    at = torch.randn(A, M, 1)
    ag = torch.randn(A, 1, M)
    tg = torch.randn(1, M, M)
    x = 0.3 + a + t + g + at + ag + tg
    pure = three_way_center(x)
    assert torch.allclose(pure, torch.zeros_like(pure), atol=2e-6)


def test_true_three_way_term_survives_and_has_zero_marginals():
    torch.manual_seed(141)
    x = torch.randn(20, 4, 4)
    pure = three_way_center(x)
    assert pure.norm() > 1e-6
    assert torch.allclose(pure.mean(0), torch.zeros_like(pure.mean(0)), atol=1e-6)
    assert torch.allclose(pure.mean(1), torch.zeros_like(pure.mean(1)), atol=1e-6)
    assert torch.allclose(pure.mean(2), torch.zeros_like(pure.mean(2)), atol=1e-6)


def _adapter_inputs(dim=8, edge_dim=4):
    binder = torch.randn(2, dim)
    target = torch.randn(4, dim)
    aa = torch.randn(20, dim)
    src = torch.tensor([0, 1, 2, 1, 2, 3], dtype=torch.long)
    dst = torch.tensor([0, 0, 0, 1, 1, 1], dtype=torch.long)
    edge = torch.randn(6, edge_dim)
    graph = InterfaceGraph(torch.stack((src, dst)), edge, 4, 2)
    return binder, target, aa, graph


def test_zero_gate_identity_and_open_gate_changes_only_canonical_logits():
    torch.manual_seed(142)
    model = TriadicRegistrationLogitAdapter(8, edge_dim=4, hidden_dim=11)
    binder, target, aa, graph = _adapter_inputs()
    base = torch.randn(1, 4, 33)
    ids = torch.arange(20, dtype=torch.long)
    zero = model(base, binder, target, aa, ids, graph)
    assert torch.equal(zero.logits, base)
    assert torch.equal(zero.residual20, torch.zeros_like(zero.residual20))
    with torch.no_grad():
        model.gate.fill_(0.8)
    opened = model(base, binder, target, aa, ids, graph)
    assert opened.residual20.norm() > 1e-7
    assert torch.allclose(opened.residual20.sum(1), torch.zeros(2), atol=1e-6)
    assert not torch.allclose(opened.logits[..., :20], base[..., :20])
    assert torch.equal(opened.logits[..., 20:], base[..., 20:])


def test_reregistration_changes_evidence_but_joint_edge_order_does_not():
    torch.manual_seed(143)
    model = TriadicRegistrationLogitAdapter(8, edge_dim=4, hidden_dim=13)
    with torch.no_grad():
        model.gate.fill_(1.0)
    binder, target, aa, graph = _adapter_inputs()
    r0, _ = model.residual20(binder, target, aa, graph)
    src, dst = graph.edge_index
    rolled = src.clone()
    for i in range(graph.n_binder):
        ix = torch.where(dst == i)[0]
        rolled[ix] = src[ix].roll(1)
    g2 = InterfaceGraph(torch.stack((rolled, dst)), graph.edge_features.clone(), 4, 2)
    r1, _ = model.residual20(binder, target, aa, g2)
    assert not torch.allclose(r0, r1)
    order = torch.tensor([4, 1, 5, 0, 3, 2])
    g3 = InterfaceGraph(graph.edge_index[:, order], graph.edge_features[order], 4, 2)
    r2, _ = model.residual20(binder, target, aa, g3)
    assert torch.allclose(r0, r2, atol=1e-6, rtol=1e-6)


def test_one_edge_neighbourhood_has_zero_signal():
    torch.manual_seed(144)
    model = TriadicRegistrationLogitAdapter(6, edge_dim=3, hidden_dim=7)
    with torch.no_grad():
        model.gate.fill_(1.0)
    graph = InterfaceGraph(torch.tensor([[0], [0]]), torch.randn(1, 3), 2, 2)
    residual, mask = model.residual20(torch.randn(2, 6), torch.randn(2, 6),
                                     torch.randn(20, 6), graph)
    assert torch.equal(residual, torch.zeros_like(residual))
    assert mask.tolist() == [False, False]


def test_gate_gets_gradient_at_zero_start():
    torch.manual_seed(145)
    model = TriadicRegistrationLogitAdapter(8, edge_dim=4, hidden_dim=9)
    binder, target, aa, graph = _adapter_inputs()
    base = torch.randn(1, 4, 33)
    ids = torch.arange(20)
    out = model(base, binder, target, aa, ids, graph).logits
    loss = (out * torch.randn_like(out)).sum()
    loss.backward()
    assert model.gate.grad is not None
    assert model.gate.grad.abs() > 0
    assert torch.equal(out.detach(), base)


def test_v14_wraps_real_tiny_esm_and_preserves_base_at_zero(case):
    original, binder_tokens, target_tokens, graph, _, _ = case
    backbone = original.backbone
    adapter = TriadicRegistrationLogitAdapter(
        backbone.embed_dim, edge_dim=graph.edge_features.shape[1], hidden_dim=16
    )
    model = TriadicLogitESM(backbone, adapter, repr_layer=1).eval()
    with torch.no_grad():
        base = backbone(binder_tokens)["logits"]
        zero = model(binder_tokens, target_tokens, graph)
        torch.testing.assert_close(zero, base, rtol=0, atol=0)
        adapter.gate.fill_(0.7)
        changed = model(binder_tokens, target_tokens, graph)
        canonical = model.canonical_token_indices
        assert (changed[0, 1:-1][:, canonical] - base[0, 1:-1][:, canonical]).abs().max() > 1e-7
        noncanonical = torch.ones(base.shape[-1], dtype=torch.bool)
        noncanonical[canonical] = False
        torch.testing.assert_close(changed[..., noncanonical], base[..., noncanonical], rtol=0, atol=0)
