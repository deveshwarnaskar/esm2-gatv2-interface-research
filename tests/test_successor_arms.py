"""Operator and capacity-arm configuration smoke tests."""
import torch
from interface_esm.factorized_model import FactorizedTargetAdapter
from interface_esm.diagnostic_model import GraphPair
from interface_esm.graph import InterfaceGraph
from interface_esm.successor import ARM_SETTINGS


def test_all_registered_arm_constructors_and_exact_capacity_counts():
    expected = {"joint": 229507, "sequence_wide": 229441,
                "pose_wide": 229776, "intra_wide": 229776}
    for arm, (mode, width, attention) in ARM_SETTINGS.items():
        model = FactorizedTargetAdapter(320, hidden_dim=width,
                                        mode=mode, attention=attention)
        if arm in expected:
            assert sum(p.numel() for p in model.parameters()) == expected[arm]
    assert ARM_SETTINGS["pose_mean"] == ("pose", 64, "mean")


def test_mean_pose_is_identity_at_zero_gate_and_accepts_cross_graph():
    model = FactorizedTargetAdapter(4, mode="pose", attention="mean")
    cross = InterfaceGraph(torch.tensor([[0, 1], [0, 1]]),
                           torch.ones(2, 16), 2, 2)
    intra = InterfaceGraph(torch.tensor([[0, 1], [1, 0]]),
                           torch.ones(2, 16), 2, 2)
    binder, target = torch.randn(2, 4), torch.randn(2, 4)
    assert torch.equal(model(binder, target, GraphPair(cross, intra)), binder)


def test_fold_sequence_capacity_matches_registered_joint_budget():
    model = FactorizedTargetAdapter(320, hidden_dim=101, mode="fold_sequence")
    assert set(model.branches) == {"sequence", "intra"}
    assert sum(p.numel() for p in model.parameters()) == 229575
    assert abs(229575 - 229507) == 68
