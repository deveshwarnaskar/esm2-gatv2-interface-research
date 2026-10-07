#!/usr/bin/env python3
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(".scratch/v7_sources/kras")
OUT = Path("results/v7_paired_target_source_freeze_20261008/kras_structure_gate.json")
AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M",
}
SPECS = {
    "RAF1": {"pdb": "6VJJ", "binder": "A", "partner": "B"},
    "PIK3CG": {"pdb": "1HE8", "binder": "B", "partner": "A"},
    "RALGDS": {"pdb": "1LFD", "binder": "B", "partner": "A"},
    "SOS1": {"pdb": "1NVW", "binder": "R", "partner": "S"},
    "DARPin_K27": {"pdb": "5O2S", "binder": "A", "partner": "B"},
    "DARPin_K55": {"pdb": "5O2T", "binder": "A", "partner": "B"},
}
CANON_PDB = "6VJJ"
CANON_CHAIN = "A"
THRESH = {
    "min_identical_core_ca_pairs": 110,
    "max_core_ca_rmsd_A": 2.0,
    "min_original_interface_residues": 5,
    "min_contact_retention": 0.70,
    "min_interface_jaccard": 0.55,
    "max_severe_backbone_clashes": 0,
    "interface_heavy_atom_cutoff_A": 5.0,
    "severe_backbone_clash_cutoff_A": 1.5,
}
SWITCH_RANGES = ((25, 40), (58, 76))
BACKBONE = {"N", "CA", "C", "O"}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def parse_chain(path: Path, chain: str) -> list[dict]:
    residues: list[dict] = []
    by_key: dict[tuple[int, str], dict] = {}
    for line in path.read_text(errors="replace").splitlines():
        if not line.startswith("ATOM  "):
            continue
        if (line[21].strip() or "_") != chain:
            continue
        aa = AA3.get(line[17:20].strip().upper())
        if aa is None:
            continue
        try:
            residue_number = int(line[22:26])
            xyz = np.array(
                [float(line[30:38]), float(line[38:46]), float(line[46:54])],
                dtype=float,
            )
        except ValueError:
            continue
        insertion = line[26].strip()
        key = (residue_number, insertion)
        atom = line[12:16].strip()
        element = line[76:78].strip().upper() or atom[0].upper()
        if element == "H":
            continue
        if key not in by_key:
            record = {"key": key, "aa": aa, "atoms": {}}
            by_key[key] = record
            residues.append(record)
        by_key[key]["atoms"][atom] = xyz
    return residues


def observed_ca(residues: list[dict]) -> list[dict]:
    return [residue for residue in residues if "CA" in residue["atoms"]]


def align(a: list[dict], b: list[dict]) -> tuple[list[tuple[int, int]], int]:
    """Deterministic Needleman-Wunsch: diagonal > up > left on exact ties."""
    n, m = len(a), len(b)
    score = np.zeros((n + 1, m + 1), dtype=np.int32)
    trace = np.zeros((n + 1, m + 1), dtype=np.int8)
    for i in range(1, n + 1):
        score[i, 0] = -2 * i
        trace[i, 0] = 1
    for j in range(1, m + 1):
        score[0, j] = -2 * j
        trace[0, j] = 2
    for i in range(1, n + 1):
        aa_i = a[i - 1]["aa"]
        for j in range(1, m + 1):
            values = (
                score[i - 1, j - 1] + (2 if aa_i == b[j - 1]["aa"] else -1),
                score[i - 1, j] - 2,
                score[i, j - 1] - 2,
            )
            best = max(values)
            score[i, j] = best
            trace[i, j] = values.index(best)
    i, j = n, m
    pairs: list[tuple[int, int]] = []
    while i or j:
        direction = trace[i, j]
        if i and j and direction == 0:
            pairs.append((i - 1, j - 1))
            i -= 1
            j -= 1
        elif i and (j == 0 or direction == 1):
            i -= 1
        else:
            j -= 1
    pairs.reverse()
    return pairs, int(score[n, m])


def kabsch(source: np.ndarray, destination: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    source_center = source.mean(0)
    destination_center = destination.mean(0)
    x = source - source_center
    y = destination - destination_center
    u, _, vt = np.linalg.svd(x.T @ y)
    rotation = u @ vt
    if np.linalg.det(rotation) < 0:
        u[:, -1] *= -1
        rotation = u @ vt
    translation = destination_center - source_center @ rotation
    fitted = source @ rotation + translation
    rmsd = float(np.sqrt(np.mean(np.sum((fitted - destination) ** 2, axis=1))))
    return rotation, translation, rmsd


def all_heavy(residues: list[dict]) -> np.ndarray:
    coordinates = []
    for residue in residues:
        coordinates.extend(residue["atoms"].values())
    return np.array(coordinates, dtype=float)


def residue_contact_set(residues: list[dict], target_xyz: np.ndarray, cutoff: float) -> set[int]:
    cutoff_sq = cutoff * cutoff
    contacts: set[int] = set()
    if target_xyz.size == 0:
        return contacts
    for index, residue in enumerate(residues):
        if not residue["atoms"]:
            continue
        atoms = np.array(list(residue["atoms"].values()))
        hit = False
        for start in range(0, len(target_xyz), 2048):
            partner = target_xyz[start : start + 2048]
            dist_sq = ((atoms[:, None, :] - partner[None, :, :]) ** 2).sum(-1)
            if np.any(dist_sq <= cutoff_sq):
                hit = True
                break
        if hit:
            contacts.add(index)
    return contacts


def min_backbone_distance_and_clashes(
    canonical_residues: list[dict], target_xyz: np.ndarray, cutoff: float
) -> tuple[float, int]:
    backbone = []
    for residue in canonical_residues:
        for atom in BACKBONE:
            if atom in residue["atoms"]:
                backbone.append(residue["atoms"][atom])
    backbone_xyz = np.array(backbone, dtype=float)
    cutoff_sq = cutoff * cutoff
    clashes = 0
    minimum_sq = float("inf")
    for start in range(0, len(target_xyz), 1024):
        partner = target_xyz[start : start + 1024]
        dist_sq = ((partner[:, None, :] - backbone_xyz[None, :, :]) ** 2).sum(-1)
        minimum_sq = min(minimum_sq, float(dist_sq.min()))
        clashes += int(np.any(dist_sq < cutoff_sq, axis=1).sum())
    return float(math.sqrt(minimum_sq)), clashes


def main() -> None:
    canonical_residues = parse_chain(ROOT / f"{CANON_PDB}.pdb", CANON_CHAIN)
    canonical_ca = observed_ca(canonical_residues)
    results = {}
    for name, spec in SPECS.items():
        source_residues = parse_chain(ROOT / f"{spec['pdb']}.pdb", spec["binder"])
        source_ca = observed_ca(source_residues)
        partner_residues = parse_chain(ROOT / f"{spec['pdb']}.pdb", spec["partner"])
        partner_xyz = all_heavy(partner_residues)
        pairs, alignment_score = align(source_ca, canonical_ca)
        identical = []
        source_to_canonical: dict[int, int] = {}
        source_key_to_full = {residue["key"]: i for i, residue in enumerate(source_residues)}
        canonical_key_to_full = {residue["key"]: i for i, residue in enumerate(canonical_residues)}
        for source_i, canonical_i in pairs:
            source_residue = source_ca[source_i]
            canonical_residue = canonical_ca[canonical_i]
            if source_residue["aa"] != canonical_residue["aa"]:
                continue
            source_to_canonical[source_key_to_full[source_residue["key"]]] = canonical_key_to_full[canonical_residue["key"]]
            canonical_number = canonical_residue["key"][0]
            if 1 <= canonical_number <= 166 and not any(
                low <= canonical_number <= high for low, high in SWITCH_RANGES
            ):
                identical.append((source_residue, canonical_residue))
        source_fit = np.array([pair[0]["atoms"]["CA"] for pair in identical])
        canonical_fit = np.array([pair[1]["atoms"]["CA"] for pair in identical])
        rotation, translation, rmsd = kabsch(source_fit, canonical_fit)
        transformed_partner = partner_xyz @ rotation + translation

        original_interface = residue_contact_set(
            source_residues, partner_xyz, THRESH["interface_heavy_atom_cutoff_A"]
        )
        mapped_original = {
            source_to_canonical[i] for i in original_interface if i in source_to_canonical
        }
        harmonized_interface = residue_contact_set(
            canonical_residues,
            transformed_partner,
            THRESH["interface_heavy_atom_cutoff_A"],
        )
        retained = len(mapped_original & harmonized_interface)
        retention = retained / len(mapped_original) if mapped_original else 0.0
        union = mapped_original | harmonized_interface
        jaccard = len(mapped_original & harmonized_interface) / len(union) if union else 0.0
        minimum_distance, clashes = min_backbone_distance_and_clashes(
            canonical_residues,
            transformed_partner,
            THRESH["severe_backbone_clash_cutoff_A"],
        )
        passed = (
            len(identical) >= THRESH["min_identical_core_ca_pairs"]
            and rmsd <= THRESH["max_core_ca_rmsd_A"]
            and len(original_interface) >= THRESH["min_original_interface_residues"]
            and retention >= THRESH["min_contact_retention"]
            and jaccard >= THRESH["min_interface_jaccard"]
            and clashes <= THRESH["max_severe_backbone_clashes"]
        )
        results[name] = {
            "pdb": spec["pdb"],
            "binder_chain": spec["binder"],
            "partner_chain": spec["partner"],
            "sequence_alignment_score": alignment_score,
            "identical_core_ca_pairs": len(identical),
            "core_ca_rmsd_A": rmsd,
            "original_interface_residues": len(original_interface),
            "mapped_original_interface_residues": len(mapped_original),
            "harmonized_interface_residues": len(harmonized_interface),
            "retained_mapped_interface_residues": retained,
            "contact_retention": retention,
            "interface_jaccard": jaccard,
            "minimum_partner_to_canonical_backbone_distance_A": minimum_distance,
            "severe_backbone_clashes": clashes,
            "passed": bool(passed),
        }

    source_hashes = {
        path.name: sha256(path) for path in sorted(ROOT.iterdir()) if path.is_file()
    }
    output = {
        "schema_version": 1,
        "score_blind": True,
        "assay_values_read": False,
        "model_outputs_read": False,
        "protocol": "docs/V7_KRAS_STRUCTURE_HARMONIZATION_GATE_20261008.md",
        "canonical": {"pdb": CANON_PDB, "chain": CANON_CHAIN},
        "thresholds": THRESH,
        "switch_ranges_excluded": [list(item) for item in SWITCH_RANGES],
        "source_hashes": source_hashes,
        "contexts": results,
        "passing_contexts": [name for name, record in results.items() if record["passed"]],
    }
    output["family_structurally_eligible"] = len(output["passing_contexts"]) >= 2
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(output, indent=2, sort_keys=True) + "\n")
    print(json.dumps(output, indent=2, sort_keys=True))
    print("output_sha256", sha256(OUT))


if __name__ == "__main__":
    main()
