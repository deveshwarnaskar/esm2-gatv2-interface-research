import pytest
import torch
from interface_esm import build_interface_graph, InterfaceGraph
from interface_esm.baselines import (BaselineInput, PlainESM2, GraphESM2,
    PSTLikeStructuralComparator, esmc_interface, proteinmpnn_interface)


def test_invalid_coordinates():
    with pytest.raises(ValueError, match="finite"):
        build_interface_graph(torch.tensor([[float("nan"), 0., 0.]]), torch.zeros(1, 3))


def test_duplicate_edges_rejected(case):
    graph = case[3]
    duplicate = InterfaceGraph(graph.edge_index.repeat(1, 2), graph.edge_features.repeat(2, 1),
                               graph.n_target, graph.n_binder)
    with pytest.raises(ValueError, match="Duplicate"):
        duplicate.validate()


def test_isolated_residue_unchanged_at_adapter(case):
    model, _, _, graph, *_ = case
    model.adapter.gate.data.fill_(0.5)
    binder, target = torch.randn(4, 32), torch.randn(3, 32)
    old_target = target.clone()
    result = model.adapter(binder, target, graph)
    torch.testing.assert_close(result[-1], binder[-1], rtol=0, atol=0)
    torch.testing.assert_close(target, old_target, rtol=0, atol=0)


def test_edge_order_does_not_matter(case):
    model, b, t, g, *_ = case
    model.adapter.gate.data.fill_(0.5)
    order = torch.randperm(g.edge_index.shape[1])
    permuted = InterfaceGraph(g.edge_index[:, order], g.edge_features[order], g.n_target, g.n_binder)
    torch.testing.assert_close(model(b, t, g), model(b, t, permuted), atol=1e-5, rtol=1e-5)


@pytest.mark.parametrize("kind", ["plain", "gat", "gatv2", "pst_like"])
def test_runnable_baseline_contract(case, kind):
    model, b, t, g, tc, bc = case
    example = BaselineInput(b, t, bc, tc, g)
    if kind == "plain":
        baseline = PlainESM2(model.backbone)
    elif kind == "pst_like":
        baseline = PSTLikeStructuralComparator(model.backbone, after_layer=1)
    else:
        baseline = GraphESM2(model.backbone, attention=kind, after_layer=1)
    output = baseline(example)
    assert output.shape == (4, 20)
    torch.testing.assert_close(output.logsumexp(-1), torch.zeros(4), atol=1e-6, rtol=0)


@pytest.mark.parametrize("factory", [esmc_interface, proteinmpnn_interface])
def test_external_baselines_fail_explicitly(case, factory):
    _, b, t, g, tc, bc = case
    with pytest.raises(NotImplementedError):
        factory()(BaselineInput(b, t, bc, tc, g))
