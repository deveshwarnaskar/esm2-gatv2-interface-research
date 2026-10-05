"""Freeze the score-blind Dockground successor component split.

This script reads only already-frozen family/physical curation artifacts. It
does not import or construct any model.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

SEED = "dockground-successor-mechanism-split-v1"
N_DEVELOPMENT_COMPONENTS = 6
EXPECTED_FAMILY_COMPONENTS_SHA256 = "c4c5b8ace7ebaa2688b2b92b811b156913ae95bc4e3ae6a2faee5b66be90fea5"
EXPECTED_PHYSICAL_RECORDS_SHA256 = "9ce084487d8f1fc986b7e5560007c78fb8d749594d3d30e97d584364a53822a3"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def split_rank(family_id: str) -> str:
    return hashlib.sha256(f"{SEED}|{family_id}".encode()).hexdigest()


def read_physical_passes(path: Path) -> dict[str, dict]:
    rows: dict[str, dict] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        row = json.loads(line)
        if row.get("status") != "PASS_ALL_SCORE_BLIND_PHYSICAL_GATES":
            continue
        pdb = row["pdb_id"].lower()
        if pdb in rows:
            raise ValueError(f"duplicate physical PASS record: {pdb}")
        rows[pdb] = row
    return rows


def build_split(family_components: dict, physical_passes: dict[str, dict]) -> dict:
    clean = family_components.get("clean_components")
    if not isinstance(clean, list) or len(clean) != 26:
        raise ValueError("expected exactly 26 frozen clean components")

    ranked = []
    seen_family = set()
    seen_pdb = set()
    for component in clean:
        family_id = component["family_id"]
        if family_id in seen_family:
            raise ValueError(f"duplicate family_id: {family_id}")
        seen_family.add(family_id)
        members = component.get("members")
        if not isinstance(members, list) or not members:
            raise ValueError(f"empty component: {family_id}")
        member_rows = []
        for member in members:
            pdb = member["pdb_id"].lower()
            if pdb in seen_pdb:
                raise ValueError(f"complex appears in multiple clean components: {pdb}")
            seen_pdb.add(pdb)
            physical = physical_passes.get(pdb)
            if physical is None:
                raise ValueError(f"clean component lacks PASS_PHYSICAL record: {pdb}")
            if member.get("anchor_overlap") is not False:
                raise ValueError(f"clean member unexpectedly anchor-overlapping: {pdb}")
            member_rows.append({
                "pdb_id": pdb,
                "example_id": f"dockground_set2:{pdb}",
                "queue_rank": int(member["queue_rank"]),
                "selection_sha256": member["selection_sha256"],
                "target_sequence_sha256": member["target_sequence_sha256"],
                "binder_sequence_sha256": member["binder_sequence_sha256"],
                "physical": physical,
            })
        ranked.append({
            "family_id": family_id,
            "rank_sha256": split_rank(family_id),
            "members": sorted(member_rows, key=lambda x: (x["queue_rank"], x["pdb_id"])),
        })

    ranked.sort(key=lambda x: (x["rank_sha256"], x["family_id"]))
    if len(seen_pdb) != 27:
        raise ValueError(f"expected 27 clean complexes, got {len(seen_pdb)}")

    for i, component in enumerate(ranked):
        component["split"] = "development" if i < N_DEVELOPMENT_COMPONENTS else "train"

    dev = [x for x in ranked if x["split"] == "development"]
    train = [x for x in ranked if x["split"] == "train"]
    if len(dev) != 6 or len(train) != 20:
        raise AssertionError("frozen component counts changed")
    if {m["pdb_id"] for c in dev for m in c["members"]} & {
        m["pdb_id"] for c in train for m in c["members"]
    }:
        raise AssertionError("train/development record overlap")

    return {
        "schema_version": 1,
        "status": "FROZEN_SCORE_BLIND_COMPONENT_SPLIT",
        "seed": SEED,
        "ranking_rule": 'SHA256(seed + "|" + family_id), ascending',
        "development_component_count": len(dev),
        "train_component_count": len(train),
        "development_record_count": sum(len(x["members"]) for x in dev),
        "train_record_count": sum(len(x["members"]) for x in train),
        "components": ranked,
        "guardrails": [
            "No model probability, loss, gradient, or checkpoint output is read.",
            "Components are the indivisible split unit.",
            "Development is mechanism-selection data, not independent confirmation.",
            "Original PR #5 validation and final holdout remain outside this split.",
        ],
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--family-components", type=Path, required=True)
    ap.add_argument("--physical-records", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()

    if sha256_file(args.family_components) != EXPECTED_FAMILY_COMPONENTS_SHA256:
        raise ValueError("family_components SHA256 changed")
    if sha256_file(args.physical_records) != EXPECTED_PHYSICAL_RECORDS_SHA256:
        raise ValueError("physical records SHA256 changed")

    family = json.loads(args.family_components.read_text(encoding="utf-8"))
    physical = read_physical_passes(args.physical_records)
    result = build_split(family, physical)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": result["status"],
        "train_components": result["train_component_count"],
        "development_components": result["development_component_count"],
        "train_records": result["train_record_count"],
        "development_records": result["development_record_count"],
        "output_sha256": sha256_file(args.output),
    }, sort_keys=True))


if __name__ == "__main__":
    main()
