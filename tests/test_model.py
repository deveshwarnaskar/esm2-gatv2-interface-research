"""Architectural evidence only: passing these tests does not establish efficacy."""
import os
import pytest
import torch
from interface_esm import CrossInterfaceAdapter, InterfaceESM, build_interface_graph, load_small_esm2
from interface_esm.objectives import mask_residues, masked_loss


def test_zero_gate_matches_upstream(case):
    model, binder, target, graph, *_ = case
    with torch.no_grad():
        expected = model.backbone(binder)["logits"]
        actual = model(binder, target, graph)
    torch.testing.assert_close(actual, expected, rtol=0, atol=0)


def test_graph_changes_binder_logits_and_target_stays_fixed(case):
    model, binder, target, graph, tc, bc = case
    model.adapter.gate.data.fill_(0.5)
    with torch.no_grad():
        target_before = model.backbone(target)["logits"]
        connected = model(binder, target, graph)
        far = model(binder, target, build_interface_graph(tc, bc + 100))
        moved = model(binder, target, build_interface_graph(tc, bc + torch.tensor([0., 1., 0.])))
        target_after = model.backbone(target)["logits"]
    assert (connected[:, 1:-1] - far[:, 1:-1]).abs().max() > 1e-5
    assert (connected[:, 1:-1] - moved[:, 1:-1]).abs().max() > 1e-5
    torch.testing.assert_close(target_before, target_after, rtol=0, atol=0)
    assert not model.backbone.layers[0]._forward_hooks


def test_common_rigid_transform_preserves_logits(case):
    model, binder, target, graph, tc, bc = case
    model.adapter.gate.data.fill_(0.5)
    rotation, _ = torch.linalg.qr(torch.randn(3, 3))
    rotation[:, 0] *= torch.linalg.det(rotation)  # proper rotation, determinant +1
    shift = torch.tensor([10., -4., 2.])
    rotated = build_interface_graph(tc @ rotation + shift, bc @ rotation + shift)
    assert torch.equal(graph.edge_index, rotated.edge_index)
    torch.testing.assert_close(graph.edge_features, rotated.edge_features, atol=2e-6, rtol=2e-5)
    with torch.no_grad():
        torch.testing.assert_close(model(binder, target, graph), model(binder, target, rotated),
                                   atol=2e-5, rtol=2e-5)


def test_gate_learns_then_message_weights_receive_gradients(case):
    model, binder, target, graph, *_ = case
    model.train()
    assert not model.backbone.training
    labels = binder.clone()
    labels[0, 2] = model.backbone.alphabet.get_idx("C")
    mask = torch.tensor([False, True, False, False])
    optimizer = torch.optim.SGD(model.adapter.parameters(), lr=0.1)
    loss = masked_loss(model(binder, target, graph), labels, mask)
    loss.backward()
    assert model.adapter.gate.grad.abs() > 0
    assert all(p.grad is None for p in model.backbone.parameters())
    optimizer.step()
    optimizer.zero_grad()
    masked_loss(model(binder, target, graph), labels, mask).backward()
    assert model.adapter.value.weight.grad.abs().sum() > 0


def test_hook_removed_after_error(case):
    model, binder, target, graph, *_ = case
    def fail(*args):
        raise RuntimeError("deliberate test failure")
    original = model.adapter.forward
    model.adapter.forward = fail
    with pytest.raises(RuntimeError, match="deliberate"):
        model(binder, target, graph)
    assert not model.backbone.layers[0]._forward_hooks
    assert not model._active
    model.adapter.forward = original
    assert torch.isfinite(model(binder, target, graph)).all()


def test_masking_hides_label_and_preserves_boundaries(case):
    model, binder, *_ = case
    mask = torch.tensor([True, False, False, True])
    result = mask_residues(binder, mask, model.backbone.mask_idx)
    assert result[0, 1] == result[0, 4] == model.backbone.mask_idx
    assert result[0, 0] == binder[0, 0] and result[0, -1] == binder[0, -1]
    assert binder[0, 1] != model.backbone.mask_idx


@pytest.mark.pretrained
@pytest.mark.skipif(os.environ.get("RUN_PRETRAINED") != "1", reason="explicit checkpoint opt-in")
def test_pretrained_8m_identity_sensitivity_and_invariance():
    torch.manual_seed(11)
    backbone, alphabet = load_small_esm2()
    model = InterfaceESM(backbone, CrossInterfaceAdapter(backbone.embed_dim), after_layer=3).eval()
    converter = alphabet.get_batch_converter()
    binder = converter([("b", "ACDE")])[2]
    target = converter([("t", "KLM")])[2]
    binder[0, 2] = alphabet.mask_idx
    tc = torch.tensor([[0., 0., 0.], [3., 0., 0.], [7., 1., 0.]])
    bc = torch.tensor([[0., 4., 0.], [3., 4., 0.], [7., 4., 0.], [20., 0., 0.]])
    graph = build_interface_graph(tc, bc)
    with torch.no_grad():
        base = backbone(binder)["logits"]
        torch.testing.assert_close(model(binder, target, graph), base, rtol=0, atol=0)
        model.adapter.gate.fill_(0.5)
        changed = model(binder, target, graph)
        assert (changed[:, 1:-1] - base[:, 1:-1]).abs().max() > 1e-5
        empty = build_interface_graph(tc, bc + 100)
        torch.testing.assert_close(model(binder, target, empty), base, rtol=0, atol=0)
        q, _ = torch.linalg.qr(torch.randn(3, 3))
        q[:, 0] *= torch.linalg.det(q)
        transformed = build_interface_graph(tc @ q + 2, bc @ q + 2)
        torch.testing.assert_close(model(binder, target, transformed), changed, atol=3e-5, rtol=3e-5)
