import json

from scripts.freeze_dockground_successor_split import (
    build_split,
    read_physical_passes,
    split_rank,
)


def component(family_id, pdbs, start_rank=1):
    return {
        "family_id": family_id,
        "members": [
            {
                "pdb_id": pdb,
                "queue_rank": start_rank + i,
                "selection_sha256": f"sel-{pdb}",
                "target_sequence_sha256": f"t-{pdb}",
                "binder_sequence_sha256": f"b-{pdb}",
                "anchor_overlap": False,
            }
            for i, pdb in enumerate(pdbs)
        ],
    }


def frozen_like_inputs():
    comps = [component(f"fam-{i:02d}", [f"p{i:03d}"]) for i in range(25)]
    comps.append(component("fam-two", ["p100", "p101"], start_rank=100))
    physical = {}
    for c in comps:
        for m in c["members"]:
            physical[m["pdb_id"]] = {
                "pdb_id": m["pdb_id"],
                "status": "PASS_ALL_SCORE_BLIND_PHYSICAL_GATES",
                "design_positions_zero_based": [1, 2],
            }
    return {"clean_components": comps}, physical


def test_split_is_deterministic_and_component_level():
    fam, physical = frozen_like_inputs()
    first = build_split(fam, physical)
    second = build_split(json.loads(json.dumps(fam)), json.loads(json.dumps(physical)))
    assert first == second
    assert first["development_component_count"] == 6
    assert first["train_component_count"] == 20
    assigned = {c["family_id"]: c["split"] for c in first["components"]}
    two = next(c for c in first["components"] if c["family_id"] == "fam-two")
    assert len(two["members"]) == 2
    assert {m["pdb_id"] for m in two["members"]} == {"p100", "p101"}
    assert two["split"] == assigned["fam-two"]


def test_rank_uses_only_seed_and_family_id():
    assert split_rank("abc") == split_rank("abc")
    assert split_rank("abc") != split_rank("def")


def test_missing_physical_pass_is_rejected():
    fam, physical = frozen_like_inputs()
    physical.pop("p010")
    try:
        build_split(fam, physical)
    except ValueError as exc:
        assert "PASS_PHYSICAL" in str(exc)
    else:
        raise AssertionError("missing physical record must fail")


def test_anchor_overlap_is_rejected():
    fam, physical = frozen_like_inputs()
    fam["clean_components"][0]["members"][0]["anchor_overlap"] = True
    try:
        build_split(fam, physical)
    except ValueError as exc:
        assert "anchor-overlapping" in str(exc)
    else:
        raise AssertionError("anchor overlap must fail")


def test_physical_jsonl_reader_uses_frozen_schema(tmp_path):
    path = tmp_path / "scan.jsonl"
    rows = [
        {
            "pdb_id": "1abc",
            "status": "PASS_ALL_SCORE_BLIND_PHYSICAL_GATES",
            "design_positions_zero_based": [1],
        },
        {
            "pdb_id": "2def",
            "status": "FAIL_SYMMETRIC_NCCO",
        },
    ]
    path.write_text("\n".join(json.dumps(x) for x in rows) + "\n")
    got = read_physical_passes(path)
    assert list(got) == ["1abc"]
    assert got["1abc"]["status"] == "PASS_ALL_SCORE_BLIND_PHYSICAL_GATES"
