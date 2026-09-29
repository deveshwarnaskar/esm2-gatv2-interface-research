"""The amended V3 decoy must preserve native receiving interface positions."""
from interface_esm.data.alignment import AlignedChain
from interface_esm.data.pinder import PinderPair


def pair():
    def chain(points):
        ca = torch.tensor(points, dtype=torch.float32)
        atoms = torch.stack((ca + torch.tensor([-0.4, 0.2, 0.0]),
                             ca, ca + torch.tensor([0.4, 0.2, 0.0])), dim=1)
        n = len(points)
        return AlignedChain("A"*n, tuple((i+1, "") for i in range(n)),
                            atoms, torch.ones((n, 3), dtype=torch.bool))
    return PinderPair("synthetic-v3", "synthetic", "train", "synthetic",
        chain([[0, 0, 0], [1, 0, 0], [0, 2, 0], [2, 2, 1]]),
        chain([[0, 0, 4], [2, 0, 4], [0, 3, 4], [3, 2, 4]]), ("a", "b"))
from interface_esm.pose_control_v3 import matched_wrong_pose_v3
from interface_esm.diagnostic_model import diagnostic_graph
import torch


def test_v3_preserves_receiving_interface_mask_and_changes_geometry():
    p = pair()
    decoy = matched_wrong_pose_v3(
        p, attempts=256, min_interface_rmsd=0.1,
        max_edge_fraction_error=0.99,
        max_mean_interface_receiver_degree_error=4,
        max_distance_quantile_error=16)
    native = diagnostic_graph(p.target, p.binder)
    native_mask = torch.bincount(native.edge_index[1], minlength=len(p.binder.sequence)) > 0
    decoy_mask = torch.bincount(decoy.graph.cross.edge_index[1],
                                 minlength=len(p.binder.sequence)) > 0
    assert torch.equal(native_mask, decoy_mask)
    assert decoy.audit["interface_receiver_mask_equal"]
    assert decoy.audit["changed_receiver_features"]
