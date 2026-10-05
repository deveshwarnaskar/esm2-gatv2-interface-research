import importlib.util
from pathlib import Path


SCRIPT = Path(__file__).parents[1] / "scripts" / "screen_dockground_successor_families.py"
spec = importlib.util.spec_from_file_location("dockground_family_screen", SCRIPT)
module = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(module)


def row(pdb_id, rank, target_component, binder_component, anchor_overlap=False):
    return {
        "pdb_id": pdb_id,
        "queue_rank": rank,
        "target_sequence_component": target_component,
        "binder_sequence_component": binder_component,
        "anchor_overlap": anchor_overlap,
    }


def test_anchor_taint_removes_entire_transitive_complex_component():
    rows = [
        row("1aaa", 1, "A", "B"),
        row("2bbb", 2, "C", "A", anchor_overlap=True),
        row("3ccc", 3, "D", "C"),
        row("4ddd", 4, "E", "F"),
    ]

    clean, excluded = module.partition_complex_components(rows)

    assert len(clean) == 1
    assert [x["pdb_id"] for x in clean[0]["members"]] == ["4ddd"]
    assert len(excluded) == 1
    assert [x["pdb_id"] for x in excluded[0]["members"]] == ["1aaa", "2bbb", "3ccc"]


def test_component_order_is_determined_by_minimum_queue_rank():
    rows = [
        row("4ddd", 9, "E", "F"),
        row("5eee", 3, "G", "H"),
        row("6fff", 7, "I", "J"),
    ]

    clean, excluded = module.partition_complex_components(rows)

    assert excluded == []
    assert [group["minimum_queue_rank"] for group in clean] == [3, 7, 9]
