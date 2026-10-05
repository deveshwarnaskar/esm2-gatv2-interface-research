from types import SimpleNamespace

import torch

from scripts.audit_successor_compute_eligibility import validate_prepared


def fake_chain(length=4, complete=True):
    atom4 = torch.ones(length, 4, dtype=torch.bool)
    if not complete:
        atom4[1, 3] = False
    return SimpleNamespace(
        sequence="A" * length,
        atom4_mask=atom4,
        atom_mask=torch.ones(length, 3, dtype=torch.bool),
    )


def expected():
    return {
        "pdb_id": "1abc",
        "example_id": "dockground_set2:1abc",
        "family_id": "fam",
        "split": "train",
        "selection_sha256": "sel",
        "physical": {
            "nested_tar_sha256": "nested",
            "receptor_pdb_sha256": "receptor",
            "decoy_pdb_sha256": "decoy",
            "design_positions_zero_based": [1, 2],
            "wrong_pose": {"model_index_1based": 7},
        },
    }


def prepared(*, binder_complete=True):
    pair = SimpleNamespace(
        target=fake_chain(),
        binder=fake_chain(complete=binder_complete),
    )
    wrong_pair = SimpleNamespace(
        target=fake_chain(),
        binder=pair.binder,
    )
    manifest = {
        "bound_pdb": "1abc",
        "selection_sha256": "sel",
        "nested_tar_sha256": "nested",
        "receptor_pdb_sha256": "receptor",
        "decoy_pdb_sha256": "decoy",
        "design_positions_zero_based": [1, 2],
        "wrong_pose": {"model_index_1based": 7},
    }
    return SimpleNamespace(pair=pair, wrong_pair=wrong_pair, manifest_row=manifest)


def test_complete_frozen_example_is_eligible():
    record = validate_prepared(prepared(), expected())
    assert record["eligible"]
    assert record["failures"] == []


def test_missing_design_backbone_atom_fails_closed():
    record = validate_prepared(prepared(binder_complete=False), expected())
    assert not record["eligible"]
    assert "binder_design_position_missing_ncco" in record["failures"]


def test_wrong_pose_index_mismatch_fails_closed():
    item = prepared()
    item.manifest_row["wrong_pose"]["model_index_1based"] = 8
    record = validate_prepared(item, expected())
    assert not record["eligible"]
    assert "wrong_pose_index_mismatch" in record["failures"]
