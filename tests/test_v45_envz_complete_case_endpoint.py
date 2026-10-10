from __future__ import annotations

import importlib.util
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "experiments" / "prepare_v45_envz_complete_case_endpoint.py"
spec = importlib.util.spec_from_file_location("v45", SCRIPT)
v45 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v45)


class V45EnvZEndpointTests(unittest.TestCase):
    def test_read_mean_on_uses_explicit_index_with_extra_export_column(self):
        text = ",index,mean_on,mean_off,std_on,std_off,fold_induction\n0,9,3.5,2.5,1,1,10\n1,10,4.0,3.0,1,1,10\n"
        with tempfile.TemporaryDirectory() as td:
            path = Path(td) / "s07.csv"
            path.write_text(text, encoding="utf-8")
            values, meta = v45.read_mean_on(path)
        self.assertEqual(values, {9: 3.5, 10: 4.0})
        self.assertEqual(meta["rows"], 2)

    def test_read_mean_on_rejects_duplicate_biological_index(self):
        text = "index,mean_on\n9,3.5\n9,4.0\n"
        with tempfile.TemporaryDirectory() as td:
            path = Path(td) / "bad.csv"
            path.write_text(text, encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "duplicate assay index"):
                v45.read_mean_on(path)

    def test_read_mean_on_rejects_nonfinite_measurement(self):
        text = "index,mean_on\n9,nan\n"
        with tempfile.TemporaryDirectory() as td:
            path = Path(td) / "bad.csv"
            path.write_text(text, encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "non-finite mean_on"):
                v45.read_mean_on(path)

    def test_frozen_context_contract(self):
        self.assertEqual(v45.EXPECTED_SHARED_MISSENSE, 1121)
        self.assertEqual(v45.CONTEXTS, {
            "Dataset S07": "OmpR",
            "Dataset S08": "RstA",
            "Dataset S09": "CpxR",
        })
        self.assertEqual(len(v45.EXPECTED_MISSING_S07), 19)
        self.assertIn("T6Q", v45.EXPECTED_MISSING_S07)
        self.assertIn("R60Q", v45.EXPECTED_MISSING_S07)


if __name__ == "__main__":
    unittest.main(verbosity=2)
