"""Score-blind atom-type and distance sensitivity for passing docked Train poses.

This does not alter the fixed 2.2 A qualification or select model scores.
"""
import argparse
import hashlib
import json
from pathlib import Path
import tempfile
from zipfile import ZipFile

from Bio.Data.PDBData import protein_letters_3to1
from Bio.PDB import PDBParser
import numpy as np
from scipy.spatial import cKDTree

from audit_train_lightdock import align, parsed


ARCHIVE_SHA = "fa1c0ec8a0568108a70f60d71088b86b678bbc3c6269e7f9309eaf7ec5f3170f"
AUDIT_SHA = "a77896a4d67fc71fc7f92db547249b34fcd5cc7a73355b7b980d4a53f83f9f94"


def description(atom):
    residue = atom.get_parent()
    return {"residue": residue.resname, "position": residue.id[1],
            "atom": atom.name, "element": atom.element.upper()}


def run(archive_path, audit_path, output):
    assert hashlib.sha256(Path(archive_path).read_bytes()).hexdigest() == ARCHIVE_SHA
    assert hashlib.sha256(Path(audit_path).read_bytes()).hexdigest() == AUDIT_SHA
    audit = json.loads(Path(audit_path).read_text())
    passing = [row for row in audit["rows"] if row["qualified"]]
    assert audit["candidate_count"] == 30 and audit["qualified_count"] == len(passing) == 1
    with tempfile.TemporaryDirectory() as directory:
        with ZipFile(archive_path) as z:
            assert all((p.startswith("experimental_lightdock_6rie/") or
                        p == "experimental_lightdock_6rie_audit.json") and ".." not in Path(p).parts
                       for p in z.namelist())
            z.extractall(directory)
        root = Path(directory) / "experimental_lightdock_6rie"
        record = json.loads((root / "source_record.json").read_text())
        assert record["split"] == "train" and record["example_id"] == audit["train_example_id"]
        native_t = next(c for c in parsed(root / "target.pdb") if c[1] == record["target"]["sequence"])
        parser = PDBParser(QUIET=True)
        target_model = next(parser.get_structure("target", str(root / "target.pdb")).get_models())
        target_atoms = [a for c in target_model for residue in c for a in residue
                        if a.element.upper() not in {"H", "D"}]
        target_xyz = np.asarray([a.coord for a in target_atoms], dtype=float)
        assert np.allclose(target_xyz, native_t[3], atol=.005)
        tree = cKDTree(target_xyz)
        rows = []
        for qualified in passing:
            path = root / "swarm_0" / qualified["file"]
            assert hashlib.sha256(path.read_bytes()).hexdigest() == qualified["sha256"]
            chains = parsed(path)
            target = next(c for c in chains if c[1] == record["target"]["sequence"])
            binder = next(c for c in chains if c[1] == record["binder"]["sequence"])
            rot, trans, rms = align(target[2], native_t[2])
            assert abs(rms - qualified["target_alignment_rmsd"]) < 1e-4
            model = next(parser.get_structure("pose", str(path)).get_models())
            matching = []
            for chain in model:
                residues = [r for r in chain if r.id[0] == " "]
                seq = "".join(protein_letters_3to1[r.resname] for r in residues)
                if seq == binder[1]:
                    matching.append(chain)
            assert len(matching) == 1
            binder_atoms = [a for r in matching[0] for a in r if a.element.upper() not in {"H", "D"}]
            xyz = np.asarray([a.coord for a in binder_atoms], dtype=float) @ rot + trans
            distances, nearest = tree.query(xyz, k=1)
            assert abs(float(distances.min()) - qualified["min_heavy_distance"]) < 1e-5
            shortest = []
            for i in np.argsort(distances)[:12]:
                shortest.append({"distance_angstrom": float(distances[i]),
                                 "binder": description(binder_atoms[i]),
                                 "target": description(target_atoms[nearest[i]])})
            rows.append({"file": qualified["file"], "sha256": qualified["sha256"],
                         "original_fixed_gate_qualified": True,
                         "binder_heavy_atoms_with_nearest_target_below":
                             {str(x): int((distances < x).sum()) for x in (2.2, 2.3, 2.5, 2.8, 3.0)},
                         "shortest_atom_pairs": shortest})
    result = {"schema": 1, "score_blind": True, "archive_sha256": ARCHIVE_SHA,
              "original_audit_sha256": AUDIT_SHA, "original_qualified_count": 1,
              "rows": rows, "limitations": ["sensitivity only; fixed 2.2 A gate remains unchanged",
                                       "nearest-target heavy pairs, no atom-type-specific energy or hydrogens",
                                       "one passing pose from one Train family; no model NLL"]}
    body = json.dumps(result, sort_keys=True, separators=(",", ":"), allow_nan=False)
    result["sha256"] = hashlib.sha256(body.encode()).hexdigest()
    Path(output).write_text(json.dumps(result, sort_keys=True, separators=(",", ":")) + "\n")
    print(result["sha256"], rows[0]["binder_heavy_atoms_with_nearest_target_below"], flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("archive")
    p.add_argument("audit")
    p.add_argument("output")
    a = p.parse_args()
    run(a.archive, a.audit, a.output)
