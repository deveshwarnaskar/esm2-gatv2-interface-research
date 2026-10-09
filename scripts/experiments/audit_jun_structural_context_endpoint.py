#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import sys
import xml.etree.ElementTree as ET
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from Bio.PDB import MMCIFParser
from Bio.SeqUtils import seq1

AA20 = "ACDEFGHIKLMNPQRSTVWY"
AA_INDEX = {aa: i for i, aa in enumerate(AA20)}
TARGETS = ["FOS", "JUN", "BATF2", "MAF", "DDIT3"]
ACCESSIONS = {
    "FOS": "ma-umsl9",
    "JUN": "ma-pvzu3",
    "BATF2": "ma-dv38s",
    "MAF": "ma-stsaw",
    "DDIT3": "ma-fruyw",
}
EXPECTED_HASHES = {
    "supp_data3.xlsx": "05a1bb524290bd5f9c85c3cb6db6654f831b7207e397feca7fdd2cbf59b7f236",
    "TableS1_wt_partners_barcodes.txt": "681c0b921564964edd05b3fcfcd04260784908d725593bdfcc722cd2c05fa2da",
    "FOS_ma-umsl9.cif": "cdddc6cfbd1aa37f1cab6679e8a4dccfc40a3a2957a4937ca790bcf940de7d4f",
    "JUN_ma-pvzu3.cif": "02ba0fb6239c8bbe02d8056798ae67812a0ef0dc434e595417e12aa253a3cda4",
    "BATF2_ma-dv38s.cif": "af7cb8c4e73df0cb42f8309bb87ad6d5916c7e6efa2fb95dae5dfd634a87b328",
    "MAF_ma-stsaw.cif": "77e8ebba7cea7faafa4881c1d5d65b5a5f02517caaf06c524bf4ce8cb8ddf37c",
    "DDIT3_ma-fruyw.cif": "14eecdabd3f073240df6dab690b0d728e1b1c8b553a85ebe5670890c5d11e2b7",
}
CONTACT_SUPPORT_A = 8.0
MIN_HEAVY_A = 1.5
MAX_JUN_CA_RMSD_A = 2.0
MIN_MATCHED_CA = 60
MIN_INTERFACE_POSITIONS = 10
MIN_SHARED_MUTANTS = 15
MIN_PAIR_RECORDS = 6
MIN_ELIGIBLE_POSITIONS = 20
BOOTSTRAPS = 20_000
BOOTSTRAP_SEED = 20261009
PERMUTATIONS = 5_000
PERMUTATION_SEED = 20261011


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def verify_sources(root: Path) -> dict[str, str]:
    observed = {}
    for name, expected in EXPECTED_HASHES.items():
        path = root / name
        if not path.exists():
            raise RuntimeError(f"missing frozen source {path}")
        digest = sha256(path)
        observed[name] = digest
        if digest != expected:
            raise RuntimeError(f"hash mismatch for {name}: {digest} != {expected}")
    return observed


def load_partner_sequences(path: Path) -> dict[str, str]:
    output = {}
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            name = (row.get("Name") or "").strip()
            sequence = (row.get("aa sequence") or "").strip().upper()
            if name and sequence:
                output[name] = sequence
    for target in ["JUN", *TARGETS]:
        if target not in output:
            raise RuntimeError(f"missing physical sequence for {target}")
        if any(aa not in AA20 for aa in output[target]):
            raise RuntimeError(f"noncanonical sequence for {target}")
    return output


def residue_sequence(chain) -> tuple[str, list]:
    residues = []
    letters = []
    for residue in chain:
        if residue.id[0] != " ":
            continue
        try:
            aa = seq1(residue.resname)
        except Exception:
            continue
        if aa not in AA20:
            continue
        residues.append(residue)
        letters.append(aa)
    return "".join(letters), residues


def ca_array(residues: list) -> np.ndarray:
    coords = []
    for residue in residues:
        if "CA" not in residue:
            coords.append([np.nan, np.nan, np.nan])
        else:
            coords.append(np.asarray(residue["CA"].coord, dtype=float))
    return np.asarray(coords, dtype=float)


def heavy_array(residues: list) -> np.ndarray:
    coords = []
    for residue in residues:
        for atom in residue:
            element = (atom.element or "").strip().upper()
            if element == "H" or atom.get_name().strip().upper().startswith("H"):
                continue
            coords.append(np.asarray(atom.coord, dtype=float))
    return np.asarray(coords, dtype=float)


def kabsch(source: np.ndarray, target: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    source_mean = source.mean(axis=0)
    target_mean = target.mean(axis=0)
    x = source - source_mean
    y = target - target_mean
    u, _, vt = np.linalg.svd(x.T @ y)
    rotation = u @ vt
    if np.linalg.det(rotation) < 0:
        u[:, -1] *= -1
        rotation = u @ vt
    translation = target_mean - source_mean @ rotation
    fitted = source @ rotation + translation
    rmsd = float(np.sqrt(np.mean(np.sum((fitted - target) ** 2, axis=1))))
    return rotation, translation, rmsd


def min_distance(a: np.ndarray, b: np.ndarray) -> float:
    best = float("inf")
    for start in range(0, len(b), 1024):
        chunk = b[start : start + 1024]
        distance_sq = ((a[:, None, :] - chunk[None, :, :]) ** 2).sum(axis=-1)
        best = min(best, float(np.sqrt(distance_sq.min())))
    return best


def load_models(root: Path, sequences: dict[str, str]) -> tuple[dict, dict]:
    parser = MMCIFParser(QUIET=True)
    models = {}
    qc = {}
    canonical_jun_ca = None
    for target in TARGETS:
        accession = ACCESSIONS[target]
        structure = parser.get_structure(target, root / f"{target}_{accession}.cif")
        model = structure[0]
        if "A" not in model or "B" not in model:
            raise RuntimeError(f"{target}: expected chains A/B")
        jun_seq, jun_residues = residue_sequence(model["A"])
        partner_seq, partner_residues = residue_sequence(model["B"])
        exact_jun = jun_seq == sequences["JUN"]
        exact_partner = partner_seq == sequences[target]
        if not exact_jun or not exact_partner:
            raise RuntimeError(
                f"{target}: sequence mismatch jun={exact_jun} partner={exact_partner} "
                f"({len(jun_seq)},{len(partner_seq)})"
            )
        jun_ca = ca_array(jun_residues)
        partner_ca = ca_array(partner_residues)
        valid = np.isfinite(jun_ca).all(axis=1)
        if target == "FOS":
            canonical_jun_ca = jun_ca.copy()
            rotation = np.eye(3)
            translation = np.zeros(3)
            rmsd = 0.0
            matched = int(valid.sum())
        else:
            canonical_valid = np.isfinite(canonical_jun_ca).all(axis=1)
            joint = valid & canonical_valid
            matched = int(joint.sum())
            rotation, translation, rmsd = kabsch(jun_ca[joint], canonical_jun_ca[joint])
        transformed_jun_ca = jun_ca @ rotation + translation
        transformed_partner_ca = partner_ca @ rotation + translation
        jun_heavy = heavy_array(jun_residues) @ rotation + translation
        partner_heavy = heavy_array(partner_residues) @ rotation + translation
        minimum_heavy = min_distance(jun_heavy, partner_heavy)
        interface_positions = int(
            np.sum(
                [
                    np.any(np.linalg.norm(transformed_partner_ca - ca[None, :], axis=1) <= CONTACT_SUPPORT_A)
                    for ca in transformed_jun_ca
                ]
            )
        )
        passed = bool(
            matched >= MIN_MATCHED_CA
            and rmsd <= MAX_JUN_CA_RMSD_A
            and minimum_heavy >= MIN_HEAVY_A
            and interface_positions >= MIN_INTERFACE_POSITIONS
        )
        qc[target] = {
            "accession": accession,
            "jun_sequence_exact": exact_jun,
            "partner_sequence_exact": exact_partner,
            "matched_jun_ca": matched,
            "jun_ca_rmsd_to_fos_A": rmsd,
            "minimum_interchain_heavy_atom_distance_A": minimum_heavy,
            "jun_positions_partner_ca_within_8A": interface_positions,
            "passed": passed,
        }
        models[target] = {
            "jun_ca": transformed_jun_ca,
            "partner_ca": transformed_partner_ca,
            "partner_sequence": partner_seq,
        }
    return models, qc


def workbook_sheet_xml(z: ZipFile, wanted: str) -> str:
    ns_main = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
    ns_rel = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
    ns_pkg = "http://schemas.openxmlformats.org/package/2006/relationships"
    workbook = ET.fromstring(z.read("xl/workbook.xml"))
    rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
    relmap = {node.attrib["Id"]: node.attrib["Target"] for node in rels.findall(f"{{{ns_pkg}}}Relationship")}
    for sheet in workbook.findall(f".//{{{ns_main}}}sheet"):
        if sheet.attrib.get("name") != wanted:
            continue
        target = relmap[sheet.attrib[f"{{{ns_rel}}}id"]]
        if target.startswith("/"):
            return target.lstrip("/")
        return "xl/" + target.lstrip("/")
    raise RuntimeError(f"worksheet {wanted!r} not found")


def load_shared_strings(z: ZipFile) -> list[str]:
    ns = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
    if "xl/sharedStrings.xml" not in z.namelist():
        return []
    root = ET.fromstring(z.read("xl/sharedStrings.xml"))
    return ["".join(t.text or "" for t in si.iter(f"{{{ns}}}t")) for si in root.findall(f"{{{ns}}}si")]


def column_letters(reference: str) -> str:
    return "".join(char for char in reference if char.isalpha())


def iter_xlsx_rows(path: Path, sheet_name: str):
    ns = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
    with ZipFile(path) as z:
        shared = load_shared_strings(z)
        sheet_path = workbook_sheet_xml(z, sheet_name)
        with z.open(sheet_path) as handle:
            header = None
            for _, row in ET.iterparse(handle, events=("end",)):
                if row.tag != f"{{{ns}}}row":
                    continue
                values = {}
                for cell in row.findall(f"{{{ns}}}c"):
                    reference = column_letters(cell.attrib.get("r", ""))
                    kind = cell.attrib.get("t")
                    value_node = cell.find(f"{{{ns}}}v")
                    value = None if value_node is None else value_node.text
                    if kind == "s" and value is not None:
                        value = shared[int(value)]
                    elif kind == "inlineStr":
                        value = "".join(t.text or "" for t in cell.iter(f"{{{ns}}}t"))
                    elif kind == "b" and value is not None:
                        value = bool(int(value))
                    values[reference] = value
                row_number = int(row.attrib.get("r", "0"))
                row.clear()
                if row_number == 1:
                    header = {col: value for col, value in values.items()}
                    continue
                if header is None:
                    raise RuntimeError("missing header row")
                yield {header[col]: value for col, value in values.items() if col in header}


def truthy(value) -> bool:
    if isinstance(value, bool):
        return value
    if value is None or value == "":
        return False
    if isinstance(value, (int, float)):
        return bool(value)
    text = str(value).strip().lower()
    return text in {"1", "true", "t", "yes"}


def finite(value) -> float | None:
    if value is None or value == "" or str(value).upper() == "NA":
        return None
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def load_specificity_profiles(path: Path, jun_sequence: str) -> tuple[dict, dict]:
    profiles: dict[int, dict[str, dict[str, float]]] = defaultdict(lambda: defaultdict(dict))
    qc = defaultdict(int)
    for row in iter_xlsx_rows(path, "Supplementary Data 2"):
        qc["rows_total"] += 1
        if truthy(row.get("filt")) or truthy(row.get("STOP")):
            continue
        qc["rows_qc"] += 1
        partner = str(row.get("bZ") or "").strip()
        if partner not in TARGETS:
            continue
        encoded = str(row.get("aa_seq") or "").strip().upper()
        if len(encoded) < len(jun_sequence):
            qc["short_sequence"] += 1
            continue
        observed = encoded[: len(jun_sequence)]
        diffs = [i for i, (wt, aa) in enumerate(zip(jun_sequence, observed)) if wt != aa]
        if len(diffs) != 1:
            continue
        position0 = diffs[0]
        mutant = observed[position0]
        if mutant not in AA_INDEX:
            continue
        value = finite(row.get("spe"))
        if value is None:
            continue
        existing = profiles[position0][partner].get(mutant)
        if existing is not None and abs(existing - value) > 1e-10:
            raise RuntimeError(f"conflicting specificity value at pos {position0+1} {partner} {mutant}")
        profiles[position0][partner][mutant] = value
        qc["finite_single_specificity_rows"] += 1
    return profiles, dict(qc)


def environment_feature(jun_ca: np.ndarray, partner_ca: np.ndarray, partner_sequence: str, position0: int) -> np.ndarray:
    distances = np.linalg.norm(partner_ca - jun_ca[position0][None, :], axis=1)
    weights = np.maximum(0.0, 1.0 - distances / CONTACT_SUPPORT_A)
    feature = np.zeros((len(partner_sequence), len(AA20)), dtype=float)
    for index, (aa, weight) in enumerate(zip(partner_sequence, weights)):
        feature[index, AA_INDEX[aa]] = weight
    return feature.reshape(-1)


def cosine_distance(first: np.ndarray, second: np.ndarray) -> float:
    norm = float(np.linalg.norm(first) * np.linalg.norm(second))
    if norm <= 1e-12:
        return float("nan")
    cosine = float(np.dot(first, second) / norm)
    return float(1.0 - np.clip(cosine, -1.0, 1.0))


def rankdata(values: np.ndarray) -> np.ndarray:
    order = np.argsort(values, kind="mergesort")
    ranks = np.empty(len(values), dtype=float)
    start = 0
    while start < len(values):
        stop = start + 1
        while stop < len(values) and values[order[stop]] == values[order[start]]:
            stop += 1
        average_rank = 0.5 * (start + stop - 1) + 1.0
        ranks[order[start:stop]] = average_rank
        start = stop
    return ranks


def spearman(first: np.ndarray, second: np.ndarray) -> float:
    if len(first) < 2 or np.ptp(first) <= 1e-12 or np.ptp(second) <= 1e-12:
        return float("nan")
    a = rankdata(first)
    b = rankdata(second)
    return float(np.corrcoef(a, b)[0, 1])


def position_matrices(
    position0: int,
    profiles: dict,
    features: dict[str, np.ndarray],
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    count = len(TARGETS)
    structural = np.full((count, count), np.nan, dtype=float)
    measured = np.full((count, count), np.nan, dtype=float)
    shared_counts = np.zeros((count, count), dtype=int)
    for i, j in combinations(range(count), 2):
        first = TARGETS[i]
        second = TARGETS[j]
        structural[i, j] = structural[j, i] = cosine_distance(features[first], features[second])
        first_profile = profiles[position0].get(first, {})
        second_profile = profiles[position0].get(second, {})
        shared = sorted(set(first_profile).intersection(second_profile))
        shared_counts[i, j] = shared_counts[j, i] = len(shared)
        if len(shared) >= MIN_SHARED_MUTANTS:
            delta = np.array([first_profile[aa] - second_profile[aa] for aa in shared], dtype=float)
            measured[i, j] = measured[j, i] = float(np.sqrt(np.mean(delta * delta)))
    return structural, measured, shared_counts


def rho_from_matrices(structural: np.ndarray, measured: np.ndarray, permutation: np.ndarray | None = None) -> tuple[float, int]:
    if permutation is not None:
        structural = structural[np.ix_(permutation, permutation)]
    first = []
    second = []
    for i, j in combinations(range(len(TARGETS)), 2):
        if np.isfinite(structural[i, j]) and np.isfinite(measured[i, j]):
            first.append(structural[i, j])
            second.append(measured[i, j])
    if len(first) < MIN_PAIR_RECORDS:
        return float("nan"), len(first)
    a = np.asarray(first, dtype=float)
    b = np.asarray(second, dtype=float)
    return spearman(a, b), len(first)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-root", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    hashes = verify_sources(args.source_root)
    sequences = load_partner_sequences(args.source_root / "TableS1_wt_partners_barcodes.txt")
    models, structure_qc = load_models(args.source_root, sequences)
    if not all(record["passed"] for record in structure_qc.values()):
        output = {
            "schema_version": 1,
            "status": "JUN_STRUCTURE_QC_FAIL_ENDPOINT_NOT_READ",
            "novelty_claim": "NONE",
            "source_hashes": hashes,
            "structure_qc": structure_qc,
            "passed": False,
            "decision": "stop JUN structural-context endpoint before reading assay endpoint",
        }
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(output, indent=2, sort_keys=True) + "\n")
        print(json.dumps({"status": output["status"], "structure_qc": structure_qc}, sort_keys=True))
        return

    profiles, assay_qc = load_specificity_profiles(args.source_root / "supp_data3.xlsx", sequences["JUN"])
    per_position = {}
    observed_rhos = []
    matrices = []
    for position0 in sorted(profiles):
        features = {
            target: environment_feature(models[target]["jun_ca"], models[target]["partner_ca"], models[target]["partner_sequence"], position0)
            for target in TARGETS
        }
        structural, measured, shared_counts = position_matrices(position0, profiles, features)
        rho, pair_count = rho_from_matrices(structural, measured)
        if not np.isfinite(rho):
            continue
        observed_rhos.append(rho)
        matrices.append((position0, structural, measured))
        per_position[str(position0 + 1)] = {
            "rho": rho,
            "pair_count": pair_count,
            "shared_mutants_min_across_eligible_pairs": int(
                min(
                    shared_counts[i, j]
                    for i, j in combinations(range(len(TARGETS)), 2)
                    if np.isfinite(measured[i, j])
                )
            ),
        }

    observed_rhos_array = np.asarray(observed_rhos, dtype=float)
    observed = float(observed_rhos_array.mean()) if len(observed_rhos_array) else float("nan")

    rng = np.random.default_rng(BOOTSTRAP_SEED)
    bootstrap = np.empty(BOOTSTRAPS, dtype=float)
    for index in range(BOOTSTRAPS):
        bootstrap[index] = rng.choice(observed_rhos_array, size=len(observed_rhos_array), replace=True).mean()
    ci = np.quantile(bootstrap, [0.025, 0.975])

    permutation_rng = np.random.default_rng(PERMUTATION_SEED)
    null = np.empty(PERMUTATIONS, dtype=float)
    permutation_degenerate_redraws = 0
    for repeat in range(PERMUTATIONS):
        rhos = []
        for _, structural, measured in matrices:
            rho = float("nan")
            for _attempt in range(1000):
                permutation = permutation_rng.permutation(len(TARGETS))
                rho, _ = rho_from_matrices(structural, measured, permutation)
                if np.isfinite(rho):
                    break
                permutation_degenerate_redraws += 1
            if not np.isfinite(rho):
                raise RuntimeError("could not draw a defined within-position null statistic after 1000 attempts")
            rhos.append(rho)
        null[repeat] = float(np.mean(rhos))
    p_value = float((1 + np.sum(null >= observed)) / (PERMUTATIONS + 1))

    passed = bool(
        len(observed_rhos_array) >= MIN_ELIGIBLE_POSITIONS
        and observed > 0
        and float(ci[0]) > 0
        and p_value < 0.05
    )
    output = {
        "schema_version": 1,
        "status": "JUN_STRUCTURAL_CONTEXT_ENDPOINT_PASS" if passed else "JUN_STRUCTURAL_CONTEXT_ENDPOINT_FAIL",
        "novelty_claim": "NONE",
        "architecture_fit_performed": False,
        "predicted_structure_provenance": True,
        "source_hashes": hashes,
        "structure_qc": structure_qc,
        "assay_qc": assay_qc,
        "cohort": {
            "measured_positions_with_any_finite_specificity": len(profiles),
            "eligible_positions": len(observed_rhos_array),
            "eligible_position_numbers": [position0 + 1 for position0, _, _ in matrices],
            "targets": TARGETS,
            "partner_pairs_per_position": 10,
        },
        "primary": {
            "equal_position_mean_spearman": observed,
            "bootstrap_ci95": [float(ci[0]), float(ci[1])],
            "bootstrap_repeats": BOOTSTRAPS,
            "bootstrap_seed": BOOTSTRAP_SEED,
            "permutation_p_one_sided": p_value,
            "permutations": PERMUTATIONS,
            "permutation_seed": PERMUTATION_SEED,
            "permutation_degenerate_redraws": permutation_degenerate_redraws,
            "per_position": per_position,
        },
        "passed": passed,
        "decision": (
            "predicted partner structural environments contain measurable one-family JUN specificity signal; any architecture development requires a separately frozen protocol and independent-family validation"
            if passed
            else "do not fit a new structure-conditioned architecture on this JUN endpoint under the current frozen route"
        ),
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "status": output["status"],
        "eligible_positions": len(observed_rhos_array),
        "mean_spearman": observed,
        "bootstrap_ci95": output["primary"]["bootstrap_ci95"],
        "permutation_p": p_value,
        "decision": output["decision"],
        "structure_qc": structure_qc,
    }, sort_keys=True))


if __name__ == "__main__":
    main()
