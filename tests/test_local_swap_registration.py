import torch

from interface_esm.graph import InterfaceGraph
from interface_esm.local_swap_registration import (
    CANONICAL_AA,
    LocalSwapInterfaceESM,
    LocalSwapRegistrationHead,
    local_swap_log_evidence,
    local_swap_registration_scores,
)


def _toy_graph(order=None):
    src = torch.tensor([0, 1, 2, 1, 2, 3], dtype=torch.long)
    dst = torch.tensor([0, 0, 0, 1, 1, 1], dtype=torch.long)
    edge = torch.tensor([
        [0.1, 0.2, 0.3, 0.4], [0.2, 0.5, 0.1, 0.7],
        [0.8, 0.3, 0.6, 0.2], [0.4, 0.9, 0.2, 0.1],
        [0.7, 0.2, 0.8, 0.5], [0.3, 0.6, 0.4, 0.9],
    ], dtype=torch.float32)
    if order is not None:
        p = torch.tensor(order, dtype=torch.long)
        src, dst, edge = src[p], dst[p], edge[p]
    return InterfaceGraph(torch.stack((src, dst)), edge, 4, 2)


def test_fast_swap_scores_equal_explicit_transpositions():
    torch.manual_seed(1)
    pair = torch.randn(5, 5, 20, dtype=torch.float64)
    fast = local_swap_registration_scores(pair)
    cols = torch.arange(5)
    expected = [pair[cols, cols].mean(dim=0)]
    for j in range(5):
        for k in range(j + 1, 5):
            p = torch.arange(5)
            p[j], p[k] = p[k].clone(), p[j].clone()
            expected.append(pair[p, cols].mean(dim=0))
    torch.testing.assert_close(fast, torch.stack(expected), rtol=0, atol=1e-12)


def test_additive_target_and_geometry_main_effects_have_zero_local_evidence():
    torch.manual_seed(2)
    pair = (torch.randn(4, 1, 20, dtype=torch.float64)
            + torch.randn(1, 4, 20, dtype=torch.float64)
            + torch.randn(1, 1, 20, dtype=torch.float64))
    torch.testing.assert_close(local_swap_log_evidence(pair),
                               torch.zeros(20, dtype=torch.float64), rtol=0, atol=1e-12)


def test_candidate_common_shift_and_joint_relabeling_are_invariant():
    torch.manual_seed(3)
    pair = torch.randn(5, 5, 20, dtype=torch.float64)
    ref = local_swap_log_evidence(pair)
    shift = torch.randn(1, 1, 20, dtype=torch.float64)
    torch.testing.assert_close(ref, local_swap_log_evidence(pair + shift), rtol=0, atol=1e-12)
    order = torch.tensor([3, 0, 4, 1, 2])
    torch.testing.assert_close(ref, local_swap_log_evidence(pair[order][:, order]),
                               rtol=0, atol=1e-12)


def test_local_head_zero_gate_and_edge_order_invariance():
    torch.manual_seed(4)
    head = LocalSwapRegistrationHead(dim=8, edge_dim=4, hidden_dim=11)
    binder, target = torch.randn(2, 8), torch.randn(4, 8)
    ref = head.forward_diagnostics(binder, target, _toy_graph())
    assert torch.equal(ref.correction, torch.zeros_like(ref.correction))
    assert ref.neighbor_mask.tolist() == [True, True]
    with torch.no_grad():
        head.gate.fill_(0.8)
    opened = head.forward_diagnostics(binder, target, _toy_graph())
    reordered = head.forward_diagnostics(binder, target, _toy_graph([4, 1, 5, 0, 3, 2]))
    assert opened.correction.norm() > 1e-7
    torch.testing.assert_close(opened.correction, reordered.correction, rtol=1e-6, atol=1e-6)


def test_actual_ablation_is_parameter_identical():
    a = LocalSwapRegistrationHead(32, hidden_dim=17, mode="local_swap")
    b = LocalSwapRegistrationHead(32, hidden_dim=17, mode="actual")
    assert sum(p.numel() for p in a.parameters()) == sum(p.numel() for p in b.parameters())
    assert set(a.state_dict()) == set(b.state_dict())


def test_empty_or_single_edge_neighborhood_has_zero_correction():
    torch.manual_seed(5)
    head = LocalSwapRegistrationHead(dim=6, edge_dim=3, hidden_dim=7)
    with torch.no_grad():
        head.gate.fill_(1.0)
    graph = InterfaceGraph(torch.tensor([[0], [0]]), torch.randn(1, 3), 2, 2)
    out = head.forward_diagnostics(torch.randn(2, 6), torch.randn(2, 6), graph)
    assert torch.equal(out.correction, torch.zeros_like(out.correction))
    assert out.neighbor_mask.tolist() == [False, False]


def test_frozen_esm_zero_gate_is_exact_logit_identity_and_open_gate_only_changes_aa_logits(case):
    original_model, binder_tokens, target_tokens, graph, _, _ = case
    backbone = original_model.backbone
    head = LocalSwapRegistrationHead(backbone.embed_dim,
                                     edge_dim=graph.edge_features.shape[1], hidden_dim=17)
    model = LocalSwapInterfaceESM(backbone, head, after_layer=1).eval()
    with torch.no_grad():
        base = backbone(binder_tokens)["logits"]
        zero = model(binder_tokens, target_tokens, graph)
        assert torch.equal(zero, base)
        head.gate.fill_(0.7)
        changed = model(binder_tokens, target_tokens, graph)
    aa_idx = torch.tensor([backbone.alphabet.get_idx(a) for a in CANONICAL_AA])
    all_idx = torch.arange(changed.shape[-1])
    non_aa = all_idx[~torch.isin(all_idx, aa_idx)]
    assert (changed[:, 1:-1, aa_idx] - base[:, 1:-1, aa_idx]).abs().max() > 1e-7
    torch.testing.assert_close(changed[:, :, non_aa], base[:, :, non_aa], rtol=0, atol=0)
    torch.testing.assert_close(changed[:, :1], base[:, :1], rtol=0, atol=0)
    torch.testing.assert_close(changed[:, -1:], base[:, -1:], rtol=0, atol=0)


def test_zero_start_gate_receives_gradient_without_unfreezing_esm(case):
    original_model, binder_tokens, target_tokens, graph, _, _ = case
    backbone = original_model.backbone
    head = LocalSwapRegistrationHead(backbone.embed_dim,
                                     edge_dim=graph.edge_features.shape[1], hidden_dim=17)
    model = LocalSwapInterfaceESM(backbone, head, after_layer=1)
    logits = model(binder_tokens, target_tokens, graph)
    (logits * torch.randn_like(logits)).sum().backward()
    assert head.gate.grad is not None and head.gate.grad.abs() > 0
    assert all(p.grad is None for p in backbone.parameters())
