import hashlib
import json
import runpy
from pathlib import Path
from types import SimpleNamespace

import pytest


SCRIPT = Path(__file__).parents[1] / "scripts" / "run_dockground_proteinmpnn_pilot.py"
mod = runpy.run_path(str(SCRIPT), run_name="dockground_pilot_test")


def _row(model_index=7):
    return {
        "queue_rank": 1,
        "bound_pdb": "1abc",
        "selection_sha256": "sel",
        "nested_tar_sha256": "nested",
        "receptor_pdb_sha256": "r",
        "decoy_pdb_sha256": "d",
        "target_length": 10,
        "binder_length": 8,
        "design_positions_zero_based": [1, 3],
        "reference_ca_interface": {"target_residues": 5, "binder_residues": 5, "contact_pairs": 9},
        "wrong_pose": {
            "model_index_1based": model_index,
            "target_interface_residues": 5,
            "binder_interface_residues": 6,
            "ca_contact_pairs": 8,
        },
    }


def test_frozen_manifest_comparison_uses_discrete_scientific_fields(tmp_path):
    row = _row()
    path = tmp_path / "manifest.json"
    path.write_text(json.dumps({"records": [row]}, indent=2) + "\n")
    got = mod["_assert_matches_frozen"]([SimpleNamespace(manifest_row=_row())], path)
    assert got == hashlib.sha256(path.read_bytes()).hexdigest()


def test_frozen_manifest_rejects_wrong_pose_change(tmp_path):
    path = tmp_path / "manifest.json"
    path.write_text(json.dumps({"records": [_row()]}) + "\n")
    with pytest.raises(ValueError, match="wrong-pose model"):
        mod["_assert_matches_frozen"]([SimpleNamespace(manifest_row=_row(8))], path)

def test_frozen_manifest_checks_ncco_plausibility_fields(tmp_path):
    row = _row()
    row["input_backbone_plausibility"] = {
        "minimum_ncco_distance_angstrom": 1.5,
        "gplus_minimum_ncco_distance_angstrom": 2.1,
        "gminus_minimum_ncco_distance_angstrom": 2.4,
    }
    path = tmp_path / "manifest.json"
    path.write_text(json.dumps({"records": [row]}) + "\n")
    observed = json.loads(json.dumps(row))
    mod["_assert_matches_frozen"]([SimpleNamespace(manifest_row=observed)], path)
    observed["input_backbone_plausibility"]["gplus_minimum_ncco_distance_angstrom"] = 2.2
    with pytest.raises(ValueError, match="N/CA/C/O plausibility mismatch"):
        mod["_assert_matches_frozen"]([SimpleNamespace(manifest_row=observed)], path)
