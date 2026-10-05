"""Focused information-isolation checks for the exploratory factorized adapter."""

import torch
import pytest

from interface_esm.factorized_model import FactorizedTargetAdapter
from interface_esm.diagnostic_model import GraphPair
from interface_esm.graph import InterfaceGraph


def pair(cross_features=None, *, empty_cross=False):
    cross_index = (torch.empty((2, 0), dtype=torch.long) if empty_cross
                   else torch.tensor([[0, 1, 0], [0, 0, 1]], dtype=torch.long))
    features = (torch.empty((0, 16)) if empty_cross else
                torch.arange(48, dtype=torch.float32).reshape(3, 16) / 48)
    if cross_features is not None:
        features = cross_features
    cross = InterfaceGraph(cross_index, features, 2, 2)
    intra = InterfaceGraph(
        torch.tensor([[0, 1], [1, 0]], dtype=torch.long),
        torch.ones(2, 16) * 0.2, 2, 2,
    )
    return GraphPair(cross, intra)


def states():
    return (torch.tensor([[0.2, -0.4, 0.8, 0.3],
                          [-0.5, 0.7, 0.1, -0.2]]),
            torch.tensor([[0.9, 0.3, -0.2, 0.1],
                          [-0.1, 0.6, 0.4, -0.7]]))


@pytest.mark.parametrize("mode", ["sequence", "pose", "intra", "joint", "fold_sequence"])
def test_zero_gates_are_exact_esm_identity_and_receive_gradient(mode):
    binder, target = states()
    model = FactorizedTargetAdapter(4, mode=mode)
    output = model(binder, target, pair())
    assert torch.equal(output, binder)
    output.square().sum().backward()
    active = [branch.gate for branch in model.branches.values()]
    assert all(p.grad is not None and torch.isfinite(p.grad) for p in active)


def test_pose_channel_cannot_read_target_sequence_values():
    binder, target = states()
    model = FactorizedTargetAdapter(4, mode="pose")
    with torch.no_grad():
        model.pose_message.gate.fill_(0.6)
    reference = model(binder, target, pair())
    changed = model(binder, target * 13 + 5, pair())
    assert torch.equal(reference, changed)
    assert not torch.allclose(reference, model(binder, target, pair(empty_cross=True)))


def test_sequence_channel_ignores_pose_graph_but_responds_to_target():
    binder, target = states()
    model = FactorizedTargetAdapter(4, mode="sequence")
    with torch.no_grad():
        model.sequence_gate.fill_(0.6)
    reference = model(binder, target, pair())
    assert torch.equal(reference, model(binder, target, pair(empty_cross=True)))
    assert not torch.allclose(reference, model(binder, target + 2, pair()))


def test_pose_channel_responds_to_geometry_features():
    binder, target = states()
    model = FactorizedTargetAdapter(4, mode="pose")
    with torch.no_grad():
        model.pose_message.gate.fill_(0.6)
    original = model(binder, target, pair())
    changed = model(binder, target, pair(torch.zeros(3, 16)))
    assert not torch.allclose(original, changed)


def test_wrong_shape_fails_before_information_mix():
    binder, target = states()
    model = FactorizedTargetAdapter(4)
    with pytest.raises(ValueError, match="Target states"):
        model(binder, target[:1], pair())


def test_pose_source_relabel_alone_is_a_null_control():
    """Zero target states make source-label permutations observationally equal."""
    binder, target = states()
    model = FactorizedTargetAdapter(4, mode="pose")
    with torch.no_grad():
        model.pose_message.gate.fill_(0.6)
    original = pair()
    altered = GraphPair(
        InterfaceGraph(
            1 - original.cross.edge_index.clone(),
            original.cross.edge_features.clone(),
            original.cross.n_target,
            original.cross.n_binder,
        ),
        original.intra,
    )
    # Swap only source indices. Receiver indices and each edge feature stay fixed.
    altered.cross.edge_index[1] = original.cross.edge_index[1]
    assert torch.allclose(model(binder, target, original),
                          model(binder, target, altered))


def test_fold_sequence_uses_target_and_intra_but_ignores_cross_pose():
    binder, target = states()
    model = FactorizedTargetAdapter(4, mode="fold_sequence")
    with torch.no_grad():
        model.sequence_gate.fill_(0.6)
        model.intra_message.gate.fill_(0.6)
    native = pair()
    reference = model(binder, target, native)
    assert torch.equal(reference, model(binder, target, pair(empty_cross=True)))
    assert not torch.allclose(reference, model(binder, target + 2, native))
    empty_intra = InterfaceGraph(torch.empty((2, 0), dtype=torch.long),
                                 torch.empty((0, 16)), 2, 2)
    no_fold = GraphPair(native.cross, empty_intra)
    assert not torch.allclose(reference, model(binder, target, no_fold))
