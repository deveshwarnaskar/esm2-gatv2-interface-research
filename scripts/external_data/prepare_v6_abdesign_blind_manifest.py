"""Create the outcome-stripped, fixed-backbone V6 AbDesign scoring manifest.

This is a source/mapping step only. The assay outcome column is deliberately
not copied into the manifest and no model output is read.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import tarfile
from collections import OrderedDict
from pathlib import Path

ALPHABET = "ACDEFGHIKLMNPQRSTVWY"
AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
EXPECTED_ARCHIVE_SHA256 = "988ef0c28b92efe5c36fa620cb4aa48164bf3d1c78c5752e4159709dba468e32"
EXPECTED_TABLE_SHA256 = "a7f0c8b8284f5f16d14ab75096c1bd25b2e4eac6a55bcc964bcc5424fbde5f6e"
EXPECTED_PDBS = (
    "1BJ1", "1BVK", "2YSS", "5F9W", "5GGS", "5GGV", "6MFP",
    "6NMS", "6NMU", "6RP8", "6XKR", "7BEJ", "7JMO", "7KF0",
)
MEMBER_PREFIX = "abdesign/AbDesign/conformation/wt/pdbs_refined/"


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parse_pdb_bytes(data: bytes) -> dict[str, list[dict]]:
    """Parse canonical ATOM residues and require complete N/CA/C/O backbones."""
    chains: dict[str, OrderedDict[tuple[int, str], dict]] = {}
    for raw in data.decode("utf-8", errors="strict").splitlines():
        if not raw.startswith("ATOM") or len(raw) < 54:
            continue
        alt = raw[16].strip()
        if alt not in ("", "A"):
            continue
        resn = raw[17:20].strip().upper()
        if resn not in AA3:
            continue
        chain = raw[21].strip()
        if not chain:
            raise ValueError("blank protein chain in standardized AbDesign PDB")
        try:
            resnum = int(raw[22:26])
        except ValueError as exc:
            raise ValueError(f"non-integer residue number: {raw[22:27]!r}") from exc
        icode = raw[26].strip().upper()
        atom = raw[12:16].strip()
        if atom not in {"N", "CA", "C", "O"}:
            continue
        try:
            xyz = [float(raw[30:38]), float(raw[38:46]), float(raw[46:54])]
        except ValueError as exc:
            raise ValueError("invalid coordinate") from exc
        chain_map = chains.setdefault(chain, OrderedDict())
        key = (resnum, icode)
        rec = chain_map.setdefault(key, {"aa": AA3[resn], "atoms": {}})
        if rec["aa"] != AA3[resn]:
            raise ValueError(f"conflicting residue identity at {chain}:{resnum}{icode}")
        rec["atoms"].setdefault(atom, xyz)

    if set(chains) != {"A", "H", "L"}:
        raise ValueError(f"expected standardized A/H/L chains, got {sorted(chains)}")
    result: dict[str, list[dict]] = {}
    for chain in ("A", "H", "L"):
        records = []
        for (resnum, icode), rec in chains[chain].items():
            missing = {"N", "CA", "C", "O"} - set(rec["atoms"])
            if missing:
                raise ValueError(f"incomplete backbone {chain}:{resnum}{icode}: {sorted(missing)}")
            records.append({
                "key": [chain, resnum, icode],
                "aa": rec["aa"],
                "atoms": rec["atoms"],
            })
        if not records:
            raise ValueError(f"empty chain {chain}")
        result[chain] = records
    return result


def chain_sequence(records: list[dict]) -> str:
    return "".join(x["aa"] for x in records)


def build_manifest(archive: Path, table: Path) -> dict:
    if sha256_file(archive) != EXPECTED_ARCHIVE_SHA256:
        raise ValueError("AbDesign archive checksum changed")
    if sha256_file(table) != EXPECTED_TABLE_SHA256:
        raise ValueError("AbDesign mutation-table checksum changed")

    with table.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        required = {
            "index", "dataset", "pdb_name", "method", "affinity_type",
            "mutation_chain_id", "orig_residue", "mutation_pos", "new_residue",
            "antigen_sequence", "heavy_sequence", "light_sequence",
        }
        if not required.issubset(reader.fieldnames or []):
            raise ValueError("AbDesign table schema changed")
        selected = [r for r in reader if r["dataset"] == "AbDesign"]

    if len(selected) != 658:
        raise ValueError(f"expected 658 AbDesign rows, got {len(selected)}")
    pdbs = tuple(sorted({r["pdb_name"].upper() for r in selected}))
    if pdbs != tuple(sorted(EXPECTED_PDBS)):
        raise ValueError(f"AbDesign PDB panel changed: {pdbs}")
    if {r["method"] for r in selected} != {"ELISA"}:
        raise ValueError("assay method changed")
    if {r["affinity_type"] for r in selected} != {"elisa_mut_to_wt_ratio"}:
        raise ValueError("endpoint schema changed")
    if {r["mutation_chain_id"] for r in selected} != {"H"}:
        raise ValueError("mutation-chain schema changed")
    if {int(r["index"]) for r in selected} != set(range(658)):
        raise ValueError("source AbDesign row indices are no longer exactly 0..657")

    structures: dict[str, dict] = {}
    parsed: dict[str, dict[str, list[dict]]] = {}
    with tarfile.open(archive, "r:gz") as tf:
        names = set(tf.getnames())
        for pdb in EXPECTED_PDBS:
            member = f"{MEMBER_PREFIX}{pdb}.pdb"
            if member not in names:
                raise ValueError(f"missing frozen WT refined structure {member}")
            fh = tf.extractfile(member)
            if fh is None:
                raise ValueError(f"cannot read {member}")
            data = fh.read()
            chains = parse_pdb_bytes(data)
            parsed[pdb] = chains
            structures[pdb] = {
                "member": member,
                "sha256": sha256_bytes(data),
                "residue_counts": {c: len(chains[c]) for c in ("H", "L", "A")},
                "sequence_sha256": {
                    c: sha256_bytes(chain_sequence(chains[c]).encode("ascii"))
                    for c in ("H", "L", "A")
                },
            }

    rows = []
    for raw in selected:
        pdb = raw["pdb_name"].upper()
        chain = raw["mutation_chain_id"]
        pos = int(raw["mutation_pos"])
        wt = raw["orig_residue"].upper()
        mut = raw["new_residue"].upper()
        if wt not in ALPHABET or mut not in ALPHABET or wt == mut:
            raise ValueError(f"invalid mutation alphabet at source index {raw['index']}")
        chains = parsed[pdb]
        heavy = chains["H"]
        matches = [i for i, rec in enumerate(heavy) if rec["key"] == ["H", pos, ""]]
        if len(matches) != 1:
            raise ValueError(f"site mapping not unique for {pdb} H:{pos}")
        seq_index = matches[0]
        if heavy[seq_index]["aa"] != wt:
            raise ValueError(
                f"WT mismatch {pdb} H:{pos}: PDB={heavy[seq_index]['aa']} table={wt}"
            )
        h_wt = chain_sequence(heavy)
        h_mut = h_wt[:seq_index] + mut + h_wt[seq_index + 1 :]
        if raw["heavy_sequence"] != h_mut:
            raise ValueError(f"mutant heavy sequence mismatch at source index {raw['index']}")
        if raw["light_sequence"] != chain_sequence(chains["L"]):
            raise ValueError(f"light sequence mismatch at source index {raw['index']}")
        if raw["antigen_sequence"] != chain_sequence(chains["A"]):
            raise ValueError(f"antigen sequence mismatch at source index {raw['index']}")
        source_index = int(raw["index"])
        rows.append({
            "source_index": source_index,
            "row_key": f"{pdb}:H:{pos}:{wt}>{mut}:{source_index}",
            "pdb_name": pdb,
            "chain": chain,
            "resnum": pos,
            "icode": "",
            "wt": wt,
            "mut": mut,
            "heavy_sequence_index_zero_based": seq_index,
        })

    unique_sites = sorted({(r["pdb_name"], r["chain"], r["resnum"], r["icode"]) for r in rows})
    return {
        "schema_version": 1,
        "protocol": "V6_ABDESIGN_SINGLE_TARGET_FALLBACK_BLIND_MANIFEST_20261007",
        "source_archive_sha256": EXPECTED_ARCHIVE_SHA256,
        "source_table_sha256": EXPECTED_TABLE_SHA256,
        "source_license": "CC BY-NC 4.0; source data are not redistributed here",
        "source_endpoint_schema": "ELISA elisa_mut_to_wt_ratio; values omitted from this manifest",
        "selection_frozen_before_model_scores": True,
        "model_outputs_read_for_selection": False,
        "assay_outcome_values_in_manifest": False,
        "counts": {
            "rows": len(rows),
            "pdb_complexes": len(structures),
            "unique_sites": len(unique_sites),
            "antigen_sequence_clusters": 13,
        },
        "structures": structures,
        "rows": rows,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--archive", type=Path, required=True)
    ap.add_argument("--table", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    result = build_manifest(args.archive, args.table)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps(result["counts"], sort_keys=True))


if __name__ == "__main__":
    main()
