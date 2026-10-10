from __future__ import annotations

import importlib.util
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
SCRIPT = HERE / "scripts" / "experiments" / "qualify_v43_envz_mutation_mapping.py"
spec = importlib.util.spec_from_file_location("v43", SCRIPT)
v43 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v43)


def test_infer_wt_ignores_stop_and_recovers_modal_sequence():
    seqs = [
        "ACD",
        "CCD",
        "AED",
        "A*D",
        "ACE",
        "ACD",
    ]
    assert v43.infer_wt(seqs) == "ACD"


def test_classify_variant_geometry():
    wt = "ACD"
    assert v43.classify_variant(wt, "ACD")["class"] == "WT"
    rec = v43.classify_variant(wt, "CCD")
    assert rec["class"] == "MISSENSE"
    assert rec["mutation_key"] == "A1C"
    stop = v43.classify_variant(wt, "A*D")
    assert stop["class"] == "STOP"
    assert stop["mutation_key"] == "C2*"
    assert v43.classify_variant(wt, "CEE")["class"] == "INVALID"
    assert v43.classify_variant(wt, "AC")["class"] == "INVALID"


def test_parse_mapping_requires_unique_indices_and_builds_classes():
    raw = (
        "index,variant\n"
        "0,ACD\n"
        "1,CCD\n"
        "2,A*D\n"
        "3,AED\n"
        "4,ACD\n"
    ).encode()
    mapping, wt, classes = v43.parse_mapping(raw)
    assert wt == "ACD"
    assert mapping[1] == "CCD"
    assert classes[1]["mutation_key"] == "A1C"
    assert classes[2]["class"] == "STOP"


def test_qualify_full_panel_logic_on_small_synthetic_geometry(monkeypatch):
    # Patch expected counts to make the decision logic testable on a toy library.
    monkeypatch.setattr(v43, "EXPECTED_TOTAL", 4)
    monkeypatch.setattr(v43, "EXPECTED_WT", 1)
    monkeypatch.setattr(v43, "EXPECTED_MISSENSE", 2)
    monkeypatch.setattr(v43, "EXPECTED_STOP", 1)
    monkeypatch.setattr(v43, "EXPECTED_LENGTH", 3)
    monkeypatch.setattr(v43, "TARGET_LABELS", ("A", "B", "C"))

    mapping = {0: "ACD", 1: "CCD", 2: "AED", 3: "A*D"}
    wt = "ACD"
    classes = {i: v43.classify_variant(wt, s) for i, s in mapping.items()}
    meta = {
        k: {"duplicate_indices": [], "rows_with_index": 4, "unique_indices": 4, "filename": f"{k}.csv", "sha256": "x"}
        for k in ("A", "B", "C")
    }
    all_sets = {k: set(mapping) for k in ("A", "B", "C")}
    result = v43.qualify(mapping, wt, classes, all_sets, meta)
    assert result["decision"] == "V43_ENVZ_MAPPING_PASS_FULL_1140"
    assert result["shared_missense_count"] == 2

    missing = {k: set(mapping) for k in ("A", "B", "C")}
    missing["A"].remove(1)
    result2 = v43.qualify(mapping, wt, classes, missing, meta)
    assert result2["decision"] == "V43_ENVZ_MAPPING_FAIL_FULL_1140"
    assert result2["per_assay"]["A"]["missing_missense_count"] == 1
