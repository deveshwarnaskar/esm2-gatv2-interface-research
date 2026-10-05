from types import SimpleNamespace

import torch

from scripts.prepare_successor_pilot_cache import build_cache_record


def chain(sequence):
    n = len(sequence)
    backbone4 = torch.arange(n * 12, dtype=torch.float32).reshape(n, 4, 3)
    return SimpleNamespace(
        sequence=sequence,
        atom4_mask=torch.ones(n, 4, dtype=torch.bool),
        atom_mask=torch.ones(n, 3, dtype=torch.bool),
        backbone=backbone4[:, :3].clone(),
        backbone4=backbone4,
    )


def prepared():
    target = chain("ACDE")
    binder = chain("FGHI")
    wrong_target = chain("ACDE")
    wrong_target.backbone = wrong_target.backbone + 10.0
    mask = torch.tensor([False, True, True, False])
    manifest = {
        "bound_pdb": "1abc",
        "selection_sha256": "sel",
        "nested_tar_sha256": "nested",
        "receptor_pdb_sha256": "receptor",
        "decoy_pdb_sha256": "decoy",
        "design_positions_zero_based": [1, 2],
        "wrong_pose": {"model_index_1based": 7},
    }
    return SimpleNamespace(
        pair=SimpleNamespace(target=target, binder=binder),
        wrong_pair=SimpleNamespace(target=wrong_target, binder=binder),
        binder_mask=mask,
        manifest_row=manifest,
    )


def expected():
    return {
        "pdb_id": "1abc",
        "example_id": "dockground_set2:1abc",
        "family_id": "fam",
        "split": "train",
        "selection_sha256": "sel",
        "binder_sequence_sha256": "binderhash",
        "target_sequence_sha256": "targethash",
        "physical": {
            "nested_tar_sha256": "nested",
            "receptor_pdb_sha256": "receptor",
            "decoy_pdb_sha256": "decoy",
            "design_positions_zero_based": [1, 2],
            "wrong_pose": {"model_index_1based": 7},
        },
    }


class FakeRunner:
    def __call__(self, pair, mask, *, include_target):
        assert include_target is False
        assert mask.tolist() == [False, True, True, False]
        return torch.log_softmax(torch.arange(40, dtype=torch.float32).reshape(2, 20), -1)


def test_build_cache_record_preserves_frozen_design_and_geometry():
    row = build_cache_record(prepared(), expected(), FakeRunner())
    assert row["pdb_id"] == "1abc"
    assert row["design_positions_zero_based"] == [1, 2]
    assert len(row["base_log_probs"]) == 2
    assert len(row["base_log_probs"][0]) == 20
    assert len(row["target_ca"]) == 4
    assert len(row["binder_design_ca"]) == 2
    assert row["wrong_pose_model_index_1based"] == 7


def test_build_cache_record_rejects_mask_drift():
    item = prepared()
    item.binder_mask = torch.tensor([True, False, True, False])
    try:
        build_cache_record(item, expected(), FakeRunner())
    except ValueError as exc:
        assert "binder mask" in str(exc)
    else:
        raise AssertionError("mask drift must fail")
