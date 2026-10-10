from __future__ import annotations

import importlib.util
import unittest
from pathlib import Path
from unittest.mock import patch

HERE = Path(__file__).resolve().parents[1]
SCRIPT = HERE / "scripts" / "experiments" / "qualify_v43_envz_mutation_mapping.py"
spec = importlib.util.spec_from_file_location("v43", SCRIPT)
v43 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v43)


class V43EnvZMappingTests(unittest.TestCase):
    def test_infer_wt_ignores_stop_and_recovers_modal_sequence(self):
        seqs = ["ACD", "CCD", "AED", "A*D", "ACE", "ACD"]
        self.assertEqual(v43.infer_wt(seqs), "ACD")

    def test_classify_variant_geometry(self):
        wt = "ACD"
        self.assertEqual(v43.classify_variant(wt, "ACD")["class"], "WT")
        rec = v43.classify_variant(wt, "CCD")
        self.assertEqual(rec["class"], "MISSENSE")
        self.assertEqual(rec["mutation_key"], "A1C")
        stop = v43.classify_variant(wt, "A*D")
        self.assertEqual(stop["class"], "STOP")
        self.assertEqual(stop["mutation_key"], "C2*")
        self.assertEqual(v43.classify_variant(wt, "CEE")["class"], "INVALID")
        self.assertEqual(v43.classify_variant(wt, "AC")["class"], "INVALID")

    def test_parse_headerless_mapping_builds_classes(self):
        raw = (
            "0,ACD\n"
            "1,CCD\n"
            "2,A*D\n"
            "3,AED\n"
            "4,ACD\n"
        ).encode()
        mapping, wt, classes = v43.parse_mapping(raw)
        self.assertEqual(wt, "ACD")
        self.assertEqual(mapping[1], "CCD")
        self.assertEqual(classes[1]["mutation_key"], "A1C")
        self.assertEqual(classes[2]["class"], "STOP")

    def test_parse_optional_header_mapping(self):
        raw = "index,variant\n0,ACD\n1,CCD\n2,A*D\n3,AED\n4,ACD\n".encode()
        mapping, wt, classes = v43.parse_mapping(raw)
        self.assertEqual(wt, "ACD")
        self.assertEqual(mapping[0], "ACD")
        self.assertEqual(classes[2]["class"], "STOP")

    def test_qualify_full_panel_logic_on_small_synthetic_geometry(self):
        mapping = {0: "ACD", 1: "CCD", 2: "AED", 3: "A*D"}
        wt = "ACD"
        classes = {i: v43.classify_variant(wt, s) for i, s in mapping.items()}
        meta = {
            k: {
                "duplicate_indices": [],
                "rows_with_index": 4,
                "unique_indices": 4,
                "filename": f"{k}.csv",
                "sha256": "x",
            }
            for k in ("A", "B", "C")
        }
        all_sets = {k: set(mapping) for k in ("A", "B", "C")}
        with (
            patch.object(v43, "EXPECTED_TOTAL", 4),
            patch.object(v43, "EXPECTED_WT", 1),
            patch.object(v43, "EXPECTED_MISSENSE", 2),
            patch.object(v43, "EXPECTED_STOP", 1),
            patch.object(v43, "EXPECTED_LENGTH", 3),
            patch.object(v43, "TARGET_LABELS", ("A", "B", "C")),
        ):
            result = v43.qualify(mapping, wt, classes, all_sets, meta)
            self.assertEqual(result["decision"], "V43_ENVZ_MAPPING_PASS_FULL_1140")
            self.assertEqual(result["shared_missense_count"], 2)

            missing = {k: set(mapping) for k in ("A", "B", "C")}
            missing["A"].remove(1)
            result2 = v43.qualify(mapping, wt, classes, missing, meta)
            self.assertEqual(result2["decision"], "V43_ENVZ_MAPPING_FAIL_FULL_1140")
            self.assertEqual(result2["per_assay"]["A"]["missing_missense_count"], 1)


if __name__ == "__main__":
    unittest.main(verbosity=2)
