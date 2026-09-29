"""The amended V3 decoy must preserve native receiving interface positions."""
from tests.test_pose_control_v2 import pair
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
