"""Tests for train-only component-aware exploratory development membership."""
from interface_esm.data.development import derive, digest


def record(identifier, split, group, component):
    return {
        "example_id": identifier, "split": split, "pdb_id": identifier,
        "cluster_id": identifier, "homology_groups": [group, "binder-" + identifier],
        "source_hashes": [identifier + "-a", identifier + "-b"],
        "target": {"sequence": "T" + identifier},
        "binder": {"sequence": "B" + identifier},
        "provenance": {"diagnostic_component": component},
    }


def test_train_only_determinism_and_linked_components():
    rows = [
        record("a", "train", "shared", "one"),
        record("b", "train", "shared", "two"),
        record("c", "train", "other-c", "three"),
        record("d", "train", "other-d", "four"),
        record("e", "train", "other-e", "five"),
        record("old-val", "val", "old", "old"),
        record("sealed-test", "test", "sealed", "sealed"),
    ]
    payload = {"schema_version": 1, "metadata": {}, "records": rows}
    original = {"payload": payload, "sha256": digest(payload)}
    first, audit = derive(original, seed=7, fraction=0.25)
    second, _ = derive(original, seed=7, fraction=0.25)
    assert first == second
    names = {r["example_id"] for r in first["payload"]["records"]}
    assert "old-val" not in names and "sealed-test" not in names
    membership = {r["example_id"]: r["split"] for r in first["payload"]["records"]}
    assert membership["a"] == membership["b"]
    assert set(membership.values()) == {"train", "val"}
    assert audit["original_val_test_ids_in_output"] == []
    assert audit["counts"]["train"] + audit["counts"]["val"] == 5
