import itertools

import torch

from interface_esm.graph import InterfaceGraph, build_interface_graph
from interface_esm.model import InterfaceESM
from interface_esm.registration_interaction import (
    RegistrationInteractionAdapter,
    double_center_pair_matrix,
    observed_minus_permutation_mean,
)


def _graph(edge_order=None):
    src = torch.tensor([0, 1, 2, 1, 2, 3], dtype=torch.long)
    dst = torch.tensor([0, 0, 0, 1, 1, 1], dtype=torch.long)
    features = torch.tensor(
        [
            [0.1, 0.2, 0.3, 0.4],
            [0.2, 0.5, 0.1, 0.7],
            [0.8, 0.3, 0.6, 0.2],
            [0.4, 0.9, 0.2, 0.1],
            [0.7, 0.2, 0.8, 0.5],
            [0.3, 0.6, 0.4, 0.9],
        ],
        dtype=torch.float32,
    )
    if edge_order is not None:
        order = torch.tensor(edge_order, dtype=torch.long)
        src, dst, features = src[order], dst[order], features[order]
    return InterfaceGraph(torch.stack((src, dst)), features, 4, 2)


def test_double_center_removes_additive_row_and_column_effects():
    torch.manual_seed(0)
    row = torch.randn(4, 1, 5)
    col = torch.randn(1, 4, 5)
    const = torch.randn(1, 1, 5)
    pair = row + col + const

    centered = double_center_pair_matrix(pair)

    assert torch.allclose(centered, torch.zeros_like(centered), atol=1e-6)


def test_double_center_diagonal_equals_exact_permutation_orbit_contrast():
    torch.manual_seed(1)
    pair = torch.randn(4, 4, 3, dtype=torch.float64)
    centered = double_center_pair_matrix(pair)
    idx = torch.arange(4)
    fast = centered[idx, idx].mean(dim=0)

    observed = pair[idx, idx].mean(dim=0)
    brute_null = []
    for permutation in itertools.permutations(range(4)):
        p = torch.tensor(permutation)
        brute_null.append(pair[p, idx].mean(dim=0))
    brute = observed - torch.stack(brute_null).mean(dim=0)

    assert torch.allclose(fast, brute, atol=1e-12, rtol=1e-12)
    assert torch.allclose(
        fast, observed_minus_permutation_mean(pair), atol=1e-12, rtol=1e-12
    )


def test_zero_gate_is_exact_identity():
    torch.manual_seed(2)
    model = RegistrationInteractionAdapter(dim=8, edge_dim=4, hidden_dim=7)
    binder = torch.randn(2, 8)
    target = torch.randn(4, 8)

    out = model.forward_diagnostics(binder, target, _graph())

    assert torch.equal(model(binder, target, _graph()), binder)
    assert torch.equal(out.hidden, binder)
    assert torch.equal(out.residual, torch.zeros_like(binder))
    assert out.neighbor_mask.tolist() == [True, True]


def test_open_gate_creates_registration_sensitive_signal():
    torch.manual_seed(3)
    model = RegistrationInteractionAdapter(dim=8, edge_dim=4, hidden_dim=9)
    with torch.no_grad():
        model.gate.fill_(1.0)
    binder = torch.randn(2, 8)
    target = torch.randn(4, 8)

    actual = model.forward_diagnostics(binder, target, _graph()).residual
    swapped = target.clone()
    swapped[[0, 1]] = swapped[[1, 0]]
    changed = model.forward_diagnostics(binder, swapped, _graph()).residual

    assert actual.norm() > 1e-7
    assert not torch.allclose(actual, changed)


def test_joint_edge_reordering_does_not_change_output():
    torch.manual_seed(4)
    model = RegistrationInteractionAdapter(dim=8, edge_dim=4, hidden_dim=9)
    with torch.no_grad():
        model.gate.fill_(0.8)
    binder = torch.randn(2, 8)
    target = torch.randn(4, 8)
    order = [4, 1, 5, 0, 3, 2]

    reference = model.forward_diagnostics(binder, target, _graph())
    reordered = model.forward_diagnostics(binder, target, _graph(order))

    assert torch.allclose(reference.hidden, reordered.hidden, atol=1e-6, rtol=1e-6)
    assert torch.allclose(reference.residual, reordered.residual, atol=1e-6, rtol=1e-6)


def test_one_edge_or_empty_neighborhood_has_zero_registration_signal():
    torch.manual_seed(5)
    model = RegistrationInteractionAdapter(dim=6, edge_dim=3, hidden_dim=7)
    with torch.no_grad():
        model.gate.fill_(1.0)
    binder = torch.randn(2, 6)
    target = torch.randn(2, 6)
    graph = InterfaceGraph(
        edge_index=torch.tensor([[0], [0]], dtype=torch.long),
        edge_features=torch.randn(1, 3),
        n_target=2,
        n_binder=2,
    )

    out = model.forward_diagnostics(binder, target, graph)

    assert torch.equal(model(binder, target, graph), binder)
    assert torch.equal(out.hidden, binder)
    assert torch.equal(out.residual, torch.zeros_like(binder))
    assert out.neighbor_mask.tolist() == [False, False]


def test_gate_receives_first_step_gradient_while_zero_start_preserves_identity():
    torch.manual_seed(6)
    model = RegistrationInteractionAdapter(dim=5, edge_dim=4, hidden_dim=8)
    binder = torch.randn(2, 5)
    target = torch.randn(4, 5)

    out = model(binder, target, _graph())
    loss = (out * torch.randn_like(out)).sum()
    loss.backward()

    assert model.gate.grad is not None
    assert model.gate.grad.abs() > 0
    assert torch.equal(out.detach(), binder)


def test_registration_adapter_plugs_into_interface_esm_without_rewriting_backbone(case):
    original_model, binder_tokens, target_tokens, graph, tc, bc = case
    backbone = original_model.backbone
    adapter = RegistrationInteractionAdapter(
        dim=backbone.embed_dim,
        edge_dim=graph.edge_features.shape[1],
        hidden_dim=16,
    )
    model = InterfaceESM(backbone, adapter, after_layer=1).eval()

    with torch.no_grad():
        base = backbone(binder_tokens)["logits"]
        zero_start = model(binder_tokens, target_tokens, graph)
        torch.testing.assert_close(zero_start, base, rtol=0, atol=0)

        adapter.gate.fill_(0.7)
        changed = model(binder_tokens, target_tokens, graph)
        assert (changed[:, 1:-1] - base[:, 1:-1]).abs().max() > 1e-7

        empty = build_interface_graph(tc, bc + 100)
        torch.testing.assert_close(
            model(binder_tokens, target_tokens, empty), base, rtol=0, atol=0
        )
