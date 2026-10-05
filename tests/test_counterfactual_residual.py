import torch

from interface_esm.counterfactual_residual import (
    GeometricInterfaceResidual,
    counterfactual_margin_loss,
    native_log_utility,
    noninterface_invariance_loss,
)
from interface_esm.graph import InterfaceGraph


def empty_graph(n_target=3, n_binder=2, edge_dim=4):
    return InterfaceGraph(
        edge_index=torch.empty((2, 0), dtype=torch.long),
        edge_features=torch.empty((0, edge_dim), dtype=torch.float32),
        n_target=n_target,
        n_binder=n_binder,
    )


def test_no_edges_is_exact_identity():
    torch.manual_seed(0)
    graph = empty_graph()
    model = GeometricInterfaceResidual(8, 7, 4, hidden_dim=6)
    binder = torch.randn(2, 8)
    target = torch.randn(3, 7)
    base = torch.randn(2, 20)

    out = model(binder, target, base, graph)

    assert torch.equal(out.conditioned_logits, base)
    assert torch.equal(out.residual_logits, torch.zeros_like(base))
    assert not out.neighbor_mask.any()


def test_residual_is_centered_and_only_applies_to_contacted_rows():
    torch.manual_seed(1)
    graph = InterfaceGraph(
        edge_index=torch.tensor([[0, 1, 2], [0, 0, 1]], dtype=torch.long),
        edge_features=torch.randn(3, 4),
        n_target=3,
        n_binder=3,
    )
    model = GeometricInterfaceResidual(8, 7, 4, hidden_dim=6)
    binder = torch.randn(3, 8)
    target = torch.randn(3, 7)
    base = torch.randn(3, 20)

    out = model(binder, target, base, graph)

    assert torch.allclose(out.residual_logits[:2].mean(-1), torch.zeros(2), atol=1e-6)
    assert torch.equal(out.residual_logits[2], torch.zeros(20))
    assert out.neighbor_mask.tolist() == [True, True, False]


def test_counterfactual_margin_prefers_native_pose_utility():
    base = torch.zeros(2, 20)
    native = base.clone()
    wrong = base.clone()
    tokens = torch.tensor([3, 5], dtype=torch.long)
    native[0, 3] = 2.0
    native[1, 5] = 2.0
    wrong[0, 3] = 0.1
    wrong[1, 5] = 0.1

    u_native = native_log_utility(base, native, tokens)
    u_wrong = native_log_utility(base, wrong, tokens)
    mask = torch.tensor([True, True])

    assert counterfactual_margin_loss(u_native, u_wrong, mask, margin=0.2) == 0
    assert counterfactual_margin_loss(u_wrong, u_native, mask, margin=0.2) > 0


def test_noninterface_invariance_is_zero_for_identical_distributions():
    logits = torch.randn(4, 20)
    mask = torch.tensor([False, True, True, False])
    loss = noninterface_invariance_loss(logits, logits.clone(), mask)
    assert torch.allclose(loss, torch.tensor(0.0), atol=1e-7)


def test_base_foundation_is_detached_from_conditioned_target_loss_by_default():
    torch.manual_seed(2)
    graph = InterfaceGraph(
        edge_index=torch.tensor([[0, 1], [0, 1]], dtype=torch.long),
        edge_features=torch.randn(2, 4),
        n_target=2,
        n_binder=2,
    )
    model = GeometricInterfaceResidual(5, 6, 4, hidden_dim=7, detach_base=True)
    binder = torch.randn(2, 5, requires_grad=True)
    target = torch.randn(2, 6, requires_grad=True)
    base = torch.randn(2, 20, requires_grad=True)

    out = model(binder, target, base, graph)
    out.conditioned_logits.square().mean().backward()

    assert base.grad is None
    assert binder.grad is None
    assert target.grad is not None


def test_native_utility_detaches_base_reference_by_default():
    base = torch.randn(3, 20, requires_grad=True)
    conditioned = torch.randn(3, 20, requires_grad=True)
    tokens = torch.tensor([1, 4, 8], dtype=torch.long)

    native_log_utility(base, conditioned, tokens).sum().backward()

    assert base.grad is None
    assert conditioned.grad is not None


def test_noninterface_loss_detaches_base_reference_by_default():
    base = torch.randn(3, 20, requires_grad=True)
    conditioned = torch.randn(3, 20, requires_grad=True)
    mask = torch.tensor([True, False, True])

    noninterface_invariance_loss(base, conditioned, mask).backward()

    assert base.grad is None
    assert conditioned.grad is not None


def test_detach_base_false_allows_joint_training_ablation():
    torch.manual_seed(3)
    graph = InterfaceGraph(
        edge_index=torch.tensor([[0, 1], [0, 1]], dtype=torch.long),
        edge_features=torch.randn(2, 4),
        n_target=2,
        n_binder=2,
    )
    model = GeometricInterfaceResidual(5, 6, 4, hidden_dim=7, detach_base=False)
    binder = torch.randn(2, 5, requires_grad=True)
    target = torch.randn(2, 6, requires_grad=True)
    base = torch.randn(2, 20, requires_grad=True)

    model(binder, target, base, graph).conditioned_logits.square().mean().backward()

    assert base.grad is not None
    assert binder.grad is not None
    assert target.grad is not None


def test_zero_interface_message_cannot_create_binder_only_correction():
    torch.manual_seed(4)
    graph = InterfaceGraph(
        edge_index=torch.tensor([[0, 1], [0, 1]], dtype=torch.long),
        edge_features=torch.randn(2, 4),
        n_target=2,
        n_binder=2,
    )
    model = GeometricInterfaceResidual(5, 6, 4, hidden_dim=7)
    with torch.no_grad():
        model.target_value.weight.zero_()
        model.edge_value.weight.zero_()
    binder = torch.randn(2, 5)
    target = torch.randn(2, 6)
    base = torch.randn(2, 20)

    out = model(binder, target, base, graph)

    assert out.neighbor_mask.all()
    assert torch.equal(out.residual_logits, torch.zeros_like(base))
    assert torch.equal(out.conditioned_logits, base)
