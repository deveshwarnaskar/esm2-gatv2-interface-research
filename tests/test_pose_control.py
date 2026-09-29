"""Physical pose-control invariants on a synthetic, label-blind complex."""
import pytest
import torch
from interface_esm.data.alignment import AlignedChain
from interface_esm.data.pinder import PinderPair
from interface_esm.pose_control import matched_wrong_pose


def chain(points):
    ca = torch.tensor(points, dtype=torch.float32)
    backbone = torch.stack((ca + torch.tensor([-0.4, 0.2, 0.0]),
                            ca, ca + torch.tensor([0.4, 0.2, 0.0])), dim=1)
    n = len(points)
    return AlignedChain("A" * n, tuple((i + 1, "") for i in range(n)),
                        backbone, torch.ones((n, 3), dtype=torch.bool))


def pair():
    return PinderPair("synthetic", "synthetic", "train", "synthetic",
        chain([[0, 0, 0], [1, 0, 0], [0, 2, 0], [2, 2, 1]]),
        chain([[0, 0, 4], [2, 0, 4], [0, 3, 4], [3, 2, 4]]),
        ("a", "b"))


def test_wrong_pose_rebuilds_geometry_and_is_reproducible():
    p = pair()
    kwargs = dict(attempts=1024, max_degree_error=3,
                  max_distance_error=16, max_edge_overlap=0.99)
    a = matched_wrong_pose(p, **kwargs)
    b = matched_wrong_pose(p, **kwargs)
    assert a.audit == b.audit
    assert torch.equal(a.graph.cross.edge_index, b.graph.cross.edge_index)
    assert torch.equal(a.graph.cross.edge_features, b.graph.cross.edge_features)
    assert a.audit["receiver_geometry_changed"]
    assert a.audit["edges"] > 0
    assert a.audit["native_edge_overlap"] <= 0.99
    assert a.graph.cross.n_target == len(p.target.sequence)
    assert a.graph.cross.n_binder == len(p.binder.sequence)
    assert a.graph.intra.n_target == len(p.binder.sequence)


def test_wrong_pose_rejects_invalid_search_and_empty_native_graph():
    p = pair()
    with pytest.raises(ValueError, match="Invalid search"):
        matched_wrong_pose(p, attempts=0)
    far = chain([[100, 0, 0], [101, 0, 0], [102, 0, 0], [103, 0, 0]])
    with pytest.raises(ValueError, match="no eligible contacts"):
        matched_wrong_pose(PinderPair("far", "far", "train", "far", far,
                                     p.binder, ("a", "b")))
