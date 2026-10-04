from dataclasses import replace

import pytest
import torch

from interface_esm.data.pinder import PinderPair
from interface_esm.dockground import canonicalize_wrong_target
from interface_esm.proteinmpnn import (
    ProteinMPNNBackboneChain,
    ProteinMPNNBackboneConditional,
)


def _chain(sequence="ACD", offset=0.0):
    n = len(sequence)
    ca = torch.stack((torch.arange(n, dtype=torch.float32) + offset,
                      torch.zeros(n), torch.zeros(n)), dim=1)
    atoms = torch.stack((
        ca + torch.tensor([-0.4, 0.0, 0.0]),
        ca,
        ca + torch.tensor([0.4, 0.0, 0.0]),
        ca + torch.tensor([0.8, 0.2, 0.0]),
    ), dim=1)
    mask4 = torch.ones(n, 4, dtype=torch.bool)
    return ProteinMPNNBackboneChain(
        sequence,
        tuple((i + 1, "") for i in range(n)),
        atoms[:, :3].clone(),
        mask4[:, :3].clone(),
        atoms,
        mask4,
    )


def _pair(target_offset=0.0):
    return PinderPair(
        "x", "1abc", "pilot", "fam",
        _chain("AC", target_offset), _chain("DEG", 5.0), ("t", "b"),
    )


def test_full_backbone_binder_only_tensors_are_target_invariant():
    runner = ProteinMPNNBackboneConditional.__new__(ProteinMPNNBackboneConditional)
    runner.device = "cpu"
    mask = torch.tensor([False, True, False])
    a = runner.tensors(_pair(0.0), mask, include_target=False)
    b = runner.tensors(_pair(100.0), mask, include_target=False)
    for x, y in zip(a, b):
        torch.testing.assert_close(x, y, rtol=0, atol=0)
    x, seq, valid, hidden, residue_idx, chain = a
    assert x.shape == (1, 3, 4, 3)
    assert valid.shape == seq.shape == residue_idx.shape == chain.shape == (1, 3)
    assert hidden.shape == (3,)
    assert seq[0, 1].item() == 20
    assert valid.all()


def test_full_backbone_query_requires_oxygen():
    pair = _pair()
    mask4 = pair.binder.atom4_mask.clone()
    mask4[1, 3] = False
    broken = replace(pair.binder, atom4_mask=mask4)
    pair = replace(pair, binder=broken)
    runner = ProteinMPNNBackboneConditional.__new__(ProteinMPNNBackboneConditional)
    runner.device = "cpu"
    with pytest.raises(ValueError, match="complete N/CA/C/O"):
        runner.tensors(pair, torch.tensor([False, True, False]), include_target=False)


def test_canonicalization_moves_oxygen_with_target_rigid_body():
    target = _chain("AC", 0.0)
    reference = _chain("DEG", 5.0).backbone4.reshape(-1, 3).double()
    wrong = reference + torch.tensor([7.0, -3.0, 2.0], dtype=torch.float64)
    moved, rmsd, rotation, translation = canonicalize_wrong_target(target, wrong, reference)
    assert rmsd < 1e-10
    expected = target.backbone4.double() @ rotation + translation
    torch.testing.assert_close(moved.backbone4.double(), expected, rtol=0, atol=2e-6)
    torch.testing.assert_close(moved.backbone.double(), moved.backbone4[:, :3].double(), rtol=0, atol=0)
