"""Geometry audit regression tests with a known global transform and pose shift."""
import importlib.util
import tempfile
import unittest
from pathlib import Path

import numpy as np

spec = importlib.util.spec_from_file_location("pose_audit", str(Path(__file__).resolve().parents[1] / "scripts" / "audit_pose_pair_invariance.py"))
pose_audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pose_audit)


def write_complex(path, global_transform=False, relative_shift=0., mutate=False, missing=False):
    lines = []
    serial = 1
    r = np.array([[0., -1, 0], [1, 0, 0], [0, 0, 1]]) if global_transform else np.eye(3)
    t = np.array([30., -17., 4.]) if global_transform else np.zeros(3)
    for chain, z in (("A", 0.), ("B", 5.)):
        for resi in range(1, 4):
            name = "GLY" if mutate and chain == "B" and resi == 2 else "ALA"
            for atom, offset in (("N", [0, 0, 0]), ("CA", [1, 0, 0]),
                                 ("C", [1, 1, 0]), ("O", [1, 1, 1])):
                if missing and chain == "B" and resi == 2 and atom == "O":
                    continue
                p = np.array([resi * 3., resi * .2, z]) + offset
                if chain == "B":
                    p[2] += relative_shift
                p = p @ r + t
                lines.append(f"ATOM  {serial:5d} {atom:4s} {name:3s} {chain}{resi:4d}    "
                             f"{p[0]:8.3f}{p[1]:8.3f}{p[2]:8.3f}{1.:6.2f}{0.:6.2f}"
                             f"          {atom[0]:>2s}\n")
                serial += 1
    Path(path).write_text("".join(lines) + "END\n")


class TestPosePair(unittest.TestCase):
    def test_global_transform_removed_and_contacts_retained(self):
        with tempfile.TemporaryDirectory() as tmp:
            native, decoy = Path(tmp) / "native.pdb", Path(tmp) / "decoy.pdb"
            write_complex(native)
            write_complex(decoy, global_transform=True, relative_shift=.25)
            result = pose_audit.report(native, decoy, "A", "B", [(1, ""), (2, "")])
            self.assertLess(result["binder_backbone_rmsd_angstrom"], 1e-3)
            self.assertLess(result["target_internal_backbone_rmsd_angstrom"], 1e-3)
            self.assertAlmostEqual(result["target_displacement_after_binder_alignment_angstrom"], .25, places=3)
            self.assertEqual(result["retained_ca_contact_positions"], 2)
            self.assertEqual(result["retained_heavy_contact_positions"], 2)

    def test_changed_sequence_and_missing_backbone_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            native, decoy = Path(tmp) / "native.pdb", Path(tmp) / "decoy.pdb"
            write_complex(native)
            write_complex(decoy, mutate=True)
            with self.assertRaisesRegex(ValueError, "not pose-only"):
                pose_audit.report(native, decoy, "A", "B", [(1, "")])
            write_complex(decoy, missing=True)
            with self.assertRaisesRegex(ValueError, "missing N/CA/C/O"):
                pose_audit.report(native, decoy, "A", "B", [(1, "")])


if __name__ == "__main__":
    unittest.main()
