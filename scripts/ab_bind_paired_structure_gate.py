"""Source-pinned, outcome-blind coordinate/annotation audit of three AB-Bind panels."""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import re
import urllib.request
from pathlib import Path

import gemmi
import numpy as np


REF = "f5af13df80000ad9e438a6ccf1147bd5f9d55dba"
BASE = f"https://raw.githubusercontent.com/sarahsirin/AB-Bind-Database/{REF}/"
PANELS = [("3BDY", "3BE1", 34), ("2NYY", "HM_2NYY", 9), ("3BN9", "HM_3BN9", 8)]
MUT = re.compile(r"^([HL]):([A-Z])(\d+)([A-Za-z]?)([A-Z])$")


def fetch(name: str, cap: int) -> tuple[bytes, str]:
    with urllib.request.urlopen(BASE + name, timeout=120) as stream:
        raw = stream.read(cap + 1)
    if len(raw) > cap:
        raise ValueError(f"source file exceeds cap: {name}")
    return raw, hashlib.sha256(raw).hexdigest()


def atoms(path: Path) -> tuple[dict, dict]:
    structure = gemmi.read_structure(str(path))
    model = structure[0]
    aa = {}
    backbone = {}
    for chain in model:
        if chain.name not in {"H", "L"}:
            continue
        for residue in chain:
            key = (chain.name, residue.seqid.num, str(residue.seqid.icode).strip().upper())
            aa[key] = gemmi.find_tabulated_residue(residue.name).one_letter_code
            for atom in residue:
                if atom.name not in {"N", "CA", "C", "O"}:
                    continue
                if str(atom.altloc) not in ("\x00", " ", "A"):
                    continue
                backbone[key + (atom.name,)] = np.array([atom.pos.x, atom.pos.y, atom.pos.z])
    return aa, backbone


def rmsd(a: np.ndarray, b: np.ndarray) -> float:
    ac, bc = a - a.mean(0), b - b.mean(0)
    u, _, vt = np.linalg.svd(ac.T @ bc)
    d = np.eye(3)
    d[-1, -1] = np.sign(np.linalg.det(u @ vt))
    rotation = u @ d @ vt
    return float(np.sqrt(np.mean(np.sum((ac @ rotation - bc) ** 2, axis=1))))


def screen(cache: Path) -> dict:
    raw, source_sha = fetch("AB-Bind_experimental_data.csv", 1_000_000)
    # Upstream CSV contains legacy single-byte characters in reference text.
    # All selected PDB IDs, mutations and assay tokens are ASCII.
    rows = list(csv.DictReader(io.StringIO(raw.decode("latin-1"))))
    if len(rows) != 1101:
        raise ValueError("AB-Bind source row count changed")
    paths = {}
    structures = {}
    sha = {}
    for name in sorted({x for a, b, _ in PANELS for x in (a, b)}):
        data, digest = fetch(name + ".pdb", 3_000_000)
        path = cache / (name + ".pdb")
        path.write_bytes(data)
        paths[name] = path
        sha[name] = digest
        structures[name] = atoms(path)
    reports = []
    for a, b, expected in PANELS:
        def mutations(pdb: str) -> dict:
            result = {}
            for row in rows:
                key = row["Mutation"]
                if row["#PDB"] == pdb and MUT.fullmatch(key):
                    if key in result:
                        raise ValueError(f"duplicate mutation entry {pdb}:{key}")
                    result[key] = {k: row[k] for k in ("Assay Name", "Assay pH", "Assay Temp (Celcius)")}
            return result
        left, right = mutations(a), mutations(b)
        shared = sorted(set(left) & set(right))
        if len(shared) != expected:
            raise ValueError(f"{a}/{b}: expected {expected} shared mutation strings, got {len(shared)}")
        a_aa, a_bb = structures[a]
        b_aa, b_bb = structures[b]
        atom_keys = sorted(set(a_bb) & set(b_bb))
        local = rmsd(np.array([a_bb[k] for k in atom_keys]), np.array([b_bb[k] for k in atom_keys])) if len(atom_keys) >= 3 else None
        checks = []
        for mut in shared:
            chain, wild, number, insertion, alternate = MUT.fullmatch(mut).groups()
            site = (chain, int(number), insertion.upper())
            found = [a_aa.get(site), b_aa.get(site)]
            checks.append({
                "mutation": mut, "site": list(site), "wild_type_found": found,
                "wild_type_matches_both": found == [wild, wild],
                "both_structures_have_backbone_at_site": all(
                    all(site + (atom,) in bb for atom in ("N", "CA", "C", "O"))
                    for bb in (a_bb, b_bb)
                ),
                "assay_metadata": [left[mut], right[mut]],
            })
        reports.append({
            "pdbs": [a, b], "pdb_sha256": [sha[a], sha[b]],
            "modeled_second_structure_flag": b.startswith("HM_"),
            "shared_mutation_count": len(shared),
            "binder_backbone_matched_atoms": len(atom_keys),
            "binder_local_rmsd_A": local,
            "wild_type_mapping_pass": sum(x["wild_type_matches_both"] for x in checks),
            "site_backbone_pass": sum(x["both_structures_have_backbone_at_site"] for x in checks),
            "mutation_checks": checks,
        })
    return {
        "protocol": "AB_BIND_PAIRED_TARGET_MUTATION_GATE_20261007",
        "source_revision": REF, "source_csv_sha256": source_sha,
        "source_rows": len(rows), "panels": reports,
        "interpretation": "Outcome-blind structural mapping only. HM-prefixed structure provenance needs confirmation; assay numeric values were not analyzed.",
    }


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    result = screen(args.cache)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
