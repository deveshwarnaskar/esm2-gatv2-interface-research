"""V4 tangential rigid pose audit invariants on a compact synthetic interface."""
import torch
from interface_esm.data.alignment import AlignedChain
from interface_esm.data.pinder import PinderPair
from interface_esm.diagnostic_model import diagnostic_graph
from interface_esm.pose_control_v4 import matched_wrong_pose_v4


def chain(points):
    ca = torch.tensor(points, dtype=torch.float32)
    atoms = torch.stack((ca+torch.tensor([-0.4, .2, 0.]),
                         ca, ca+torch.tensor([.4, .2, 0.])), dim=1)
    n = len(points)
    return AlignedChain("A"*n, tuple((i+1, "") for i in range(n)),
                        atoms, torch.ones((n, 3), dtype=torch.bool))


def test_v4_reproducible_and_interface_receiver_preserved():
    pair = PinderPair("synthetic-v4", "synthetic", "train", "synthetic",
        chain([[0, 0, 0], [1, 0, 0], [0, 2, 0], [2, 2, 1]]),
        chain([[0, 0, 4], [2, 0, 4], [0, 3, 4], [3, 2, 4]]), ("a", "b"))
    options = dict(attempts=256, max_edge_fraction_error=.99,
                   max_mean_interface_receiver_degree_error=4,
                   max_distance_quantile_error=16)
    a = matched_wrong_pose_v4(pair, **options)
    b = matched_wrong_pose_v4(pair, **options)
    native = diagnostic_graph(pair.target, pair.binder)
    nm = torch.bincount(native.edge_index[1], minlength=4)>0
    dm = torch.bincount(a.graph.cross.edge_index[1], minlength=4)>0
    assert torch.equal(nm, dm)
    assert a.audit == b.audit
    assert a.audit["interface_rmsd"] >= 2.5
    assert a.audit["changed_receiver_features"]
