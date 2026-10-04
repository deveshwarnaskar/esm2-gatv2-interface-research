from dataclasses import replace
import math

import torch

from interface_esm.data.alignment import AlignedChain
from interface_esm.dockground import (
    canonicalize_wrong_target,
    interface_stats,
    kabsch_row_transform,
    select_wrong_pose,
)


def _rotation_z(theta):
    c, s = math.cos(theta), math.sin(theta)
    return torch.tensor([[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]], dtype=torch.float64)


def _chain(points):
    points = torch.as_tensor(points, dtype=torch.float32)
    backbone = torch.stack((points + torch.tensor([-0.2, 0.0, 0.0]),
                            points,
                            points + torch.tensor([0.2, 0.0, 0.0])), dim=1)
    mask = torch.ones(len(points), 3, dtype=torch.bool)
    sequence = "A" * len(points)
    return AlignedChain(sequence, tuple((i + 1, "") for i in range(len(points))),
                        backbone, mask)


def test_kabsch_row_transform_recovers_rigid_motion():
    moving = torch.tensor([[0., 0., 0.], [1., 0., 0.], [0., 2., 0.], [0., 0., 3.]])
    rotation = _rotation_z(0.7)
    translation = torch.tensor([4., -2., 1.], dtype=torch.float64)
    fixed = moving.double() @ rotation + translation
    fit_r, fit_t, rmsd = kabsch_row_transform(moving, fixed)
    torch.testing.assert_close(fit_r, rotation, atol=1e-10, rtol=1e-10)
    torch.testing.assert_close(fit_t, translation, atol=1e-10, rtol=1e-10)
    assert rmsd < 1e-10


def test_canonicalize_wrong_target_keeps_missing_atoms_zero():
    target = _chain([[0, 0, 0], [1, 0, 0]])
    mask = target.atom_mask.clone()
    mask[1, 2] = False
    backbone = target.backbone.clone()
    backbone[1, 2] = 0
    target = replace(target, backbone=backbone, atom_mask=mask)
    target.validate()

    reference = torch.tensor([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]])
    rotation = _rotation_z(0.4)
    translation = torch.tensor([5., 3., -2.], dtype=torch.float64)
    wrong = (reference.double() - translation) @ rotation.T
    moved, rmsd, _, _ = canonicalize_wrong_target(target, wrong, reference)
    assert rmsd < 1e-10
    assert torch.equal(moved.backbone[~mask], torch.zeros_like(moved.backbone[~mask]))
    assert not torch.allclose(moved.backbone[mask], target.backbone[mask])


def test_select_wrong_pose_uses_geometry_only_and_interface_match():
    target_ca = torch.tensor([[0., y, 0.] for y in range(6)])
    target_heavy = target_ca.clone()
    ref_ca = torch.tensor([[4., y, 0.] for y in range(6)])
    ref_heavy = ref_ca.clone()
    assert interface_stats(target_ca, ref_ca)[:2] == (6, 6)

    # Candidate 2 is a rigid translation with a matched interface but too close
    # to the reference pose to qualify as an intentionally wrong pose.
    cand2 = ref_ca + torch.tensor([0., 0., 2.])
    # Candidate 3 is far away but loses the interface. Candidate 4 keeps a
    # matched interface and must win regardless of list order.
    cand3 = ref_ca + torch.tensor([9., 0., 0.])
    cand4 = ref_ca + torch.tensor([0., 0., 6.])
    candidates = [(4, cand4, cand4), (3, cand3, cand3), (2, cand2, cand2)]
    chosen = select_wrong_pose(
        target_heavy, target_ca, ref_heavy, ref_ca, candidates,
        minimum_ligand_rmsd=5.0, minimum_heavy_distance=1.0,
        minimum_interface_residues=2, interface_fraction_low=0.3,
        interface_fraction_high=1.5,
    )
    assert chosen.model_index_1based == 4
    assert chosen.ligand_ca_rmsd >= 5.0
    assert chosen.rigid_fit_rmsd < 1e-6
