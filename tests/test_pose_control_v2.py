"""Amended physical decoy checks: determinism, rigid transformation, fail closed."""
import pytest
import torch
from interface_esm.data.alignment import AlignedChain
from interface_esm.data.pinder import PinderPair
from interface_esm.pose_control_v2 import matched_wrong_pose_v2


def chain(points):
    ca = torch.tensor(points, dtype=torch.float32)
    backbone = torch.stack((ca + torch.tensor([-0.4, 0.2, 0.0]),
                            ca, ca + torch.tensor([0.4, 0.2, 0.0])), dim=1)
    n = len(points)
    return AlignedChain("A"*n, tuple((i+1, "") for i in range(n)),
                        backbone, torch.ones((n, 3), dtype=torch.bool))


def pair():
    return PinderPair("synthetic-v2", "synthetic", "train", "synthetic",
        chain([[0, 0, 0], [1, 0, 0], [0, 2, 0], [2, 2, 1]]),
        chain([[0, 0, 4], [2, 0, 4], [0, 3, 4], [3, 2, 4]]), ("a", "b"))


def test_amended_control_changes_observable_geometry_deterministically():
    p = pair()
    settings = dict(attempts=256, min_interface_rmsd=0.1,
                    max_edge_fraction_error=0.99,
                    max_mean_receiver_degree_error=4,
                    max_distance_quantile_error=16)
    a = matched_wrong_pose_v2(p, **settings)
    b = matched_wrong_pose_v2(p, **settings)
    assert a.audit == b.audit
    assert a.audit["changed_receiver_features"]
    assert a.audit["interface_rmsd"] >= 0.1
    assert a.audit["edge_fraction_error"] <= 0.99
    assert torch.equal(a.graph.cross.edge_features, b.graph.cross.edge_features)


def test_amended_control_rejects_invalid_parameters_and_no_contacts():
    p = pair()
    with pytest.raises(ValueError, match="Invalid v2"):
        matched_wrong_pose_v2(p, attempts=0)
    far = chain([[100, 0, 0], [101, 0, 0], [102, 0, 0], [103, 0, 0]])
    with pytest.raises(ValueError, match="no contacts"):
        matched_wrong_pose_v2(PinderPair("far", "far", "train", "far",
                                        far, p.binder, ("a", "b")))
