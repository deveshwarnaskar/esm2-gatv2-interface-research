#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import sys
import xml.etree.ElementTree as ET
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from zipfile import ZipFile

import numpy as np

AA20 = set("ACDEFGHIKLMNPQRSTVWY")
BOOTSTRAPS = 20_000
BOOTSTRAP_SEED = 20261009
PERMUTATIONS = 5_000
PERMUTATION_SEED = 20261010
CONTACT_CUTOFF_A = 5.0
BACKBONE = {"N", "CA", "C", "O"}
ASSAYS = {
    "RAF1": "BindingPCA RAF1RBD",
    "PIK3CG": "BindingPCA PIK3CGRBD",
    "RALGDS": "BindingPCA RALGDSRBD",
    "DARPin_K27": "BindingPCA DARPin K27",
    "DARPin_K55": "BindingPCA DARPin K55",
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def load_harmonizer(path: Path):
    spec = importlib.util.spec_from_file_location("v7_kras_harmonizer", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load harmonizer {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def column_letters(reference: str) -> str:
    return "".join(char for char in reference if char.isalpha())


def load_shared_strings(z: ZipFile) -> list[str]:
    namespace = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
    root = ET.fromstring(z.read("xl/sharedStrings.xml"))
    return [
        "".join(t.text or "" for t in si.iter(f"{{{namespace}}}t"))
        for si in root.findall(f"{{{namespace}}}si")
    ]


def iter_table_rows(path: Path):
    namespace = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
    with ZipFile(path) as z:
        shared = load_shared_strings(z)
        with z.open("xl/worksheets/sheet2.xml") as handle:
            for _, element in ET.iterparse(handle, events=("end",)):
                if element.tag != f"{{{namespace}}}row":
                    continue
                values = {}
                for cell in element.findall(f"{{{namespace}}}c"):
                    ref = column_letters(cell.attrib.get("r", ""))
                    value_node = cell.find(f"{{{namespace}}}v")
                    value = None if value_node is None else value_node.text
                    if cell.attrib.get("t") == "s" and value is not None:
                        value = shared[int(value)]
                    elif cell.attrib.get("t") == "inlineStr":
                        value = "".join(t.text or "" for t in cell.iter(f"{{{namespace}}}t"))
                    values[ref] = value
                row_number = int(element.attrib.get("r", "0"))
                element.clear()
                if row_number > 1:
                    yield values


def extract_effects(table_path: Path) -> tuple[str, dict[str, dict[tuple[int, str, str], float]], dict]:
    assay_to_context = {assay: context for context, assay in ASSAYS.items()}
    wt_by_block: dict[tuple[str, str], tuple[str, float]] = {}
    wt_sequences = set()
    for row in iter_table_rows(table_path):
        assay = row.get("M")
        if assay not in assay_to_context or row.get("D") != "1":
            continue
        block = str(row.get("A"))
        sequence = str(row.get("B"))
        fitness = float(row["E"])
        wt_by_block[(assay, block)] = (sequence, fitness)
        wt_sequences.add(sequence)
    if len(wt_sequences) != 1:
        raise RuntimeError(f"expected one common WT sequence, found {len(wt_sequences)}")
    wt_sequence = next(iter(wt_sequences))

    grouped: dict[str, dict[tuple[int, str, str], list[float]]] = {
        context: defaultdict(list) for context in ASSAYS
    }
    malformed = defaultdict(int)
    rows_seen = defaultdict(int)
    for row in iter_table_rows(table_path):
        assay = row.get("M")
        if assay not in assay_to_context or row.get("C") != "1":
            continue
        context = assay_to_context[assay]
        block = str(row.get("A"))
        key = (assay, block)
        if key not in wt_by_block:
            malformed[context] += 1
            continue
        sequence = str(row.get("B"))
        block_wt, wt_fitness = wt_by_block[key]
        if len(sequence) != len(block_wt):
            malformed[context] += 1
            continue
        differences = [i for i, (a, b) in enumerate(zip(block_wt, sequence)) if a != b]
        if len(differences) != 1:
            malformed[context] += 1
            continue
        index = differences[0]
        wt = block_wt[index]
        mutant = sequence[index]
        if wt not in AA20 or mutant not in AA20:
            continue
        effect = float(row["E"]) - wt_fitness
        grouped[context][(index + 1, wt, mutant)].append(effect)
        rows_seen[context] += 1

    collapsed: dict[str, dict[tuple[int, str, str], float]] = {}
    duplicate_counts = {}
    for context, records in grouped.items():
        collapsed[context] = {mutation: float(np.mean(values)) for mutation, values in records.items()}
        duplicate_counts[context] = int(sum(max(len(values) - 1, 0) for values in records.values()))
    metadata = {
        "single_rows_used": dict(rows_seen),
        "malformed_rows": dict(malformed),
        "duplicate_block_observations_collapsed": duplicate_counts,
        "unique_mutations_per_context": {context: len(values) for context, values in collapsed.items()},
    }
    return wt_sequence, collapsed, metadata


def assay_to_structure_mapping(wt_sequence: str, harmonizer, canonical_residues: list[dict]) -> tuple[dict[int, int], dict]:
    canonical_ca = harmonizer.observed_ca(canonical_residues)
    assay = [{"aa": aa, "atoms": {}, "key": (index + 1, "")} for index, aa in enumerate(wt_sequence)]
    pairs, score = harmonizer.align(assay, canonical_ca)
    canonical_key_to_full = {residue["key"]: index for index, residue in enumerate(canonical_residues)}
    mapping = {}
    mismatch = 0
    incomplete = 0
    for assay_i, canonical_i in pairs:
        canonical = canonical_ca[canonical_i]
        if assay[assay_i]["aa"] != canonical["aa"]:
            mismatch += 1
            continue
        full_index = canonical_key_to_full[canonical["key"]]
        residue = canonical_residues[full_index]
        if not BACKBONE.issubset(residue["atoms"]):
            incomplete += 1
            continue
        mapping[assay_i + 1] = full_index
    return mapping, {
        "alignment_score": score,
        "mapped_complete_exact_positions": len(mapping),
        "aligned_identity_mismatches_excluded": mismatch,
        "incomplete_backbone_positions_excluded": incomplete,
    }


def transformed_partners(pdb_root: Path, harmonizer, canonical_residues: list[dict]) -> dict[str, np.ndarray]:
    canonical_ca = harmonizer.observed_ca(canonical_residues)
    result = {}
    for context in ASSAYS:
        spec = harmonizer.SPECS[context]
        source_residues = harmonizer.parse_chain(pdb_root / f"{spec['pdb']}.pdb", spec["binder"])
        source_ca = harmonizer.observed_ca(source_residues)
        partner_residues = harmonizer.parse_chain(pdb_root / f"{spec['pdb']}.pdb", spec["partner"])
        partner_xyz = harmonizer.all_heavy(partner_residues)
        pairs, _ = harmonizer.align(source_ca, canonical_ca)
        identical = []
        for source_i, canonical_i in pairs:
            source_residue = source_ca[source_i]
            canonical_residue = canonical_ca[canonical_i]
            if source_residue["aa"] != canonical_residue["aa"]:
                continue
            canonical_number = canonical_residue["key"][0]
            if 1 <= canonical_number <= 166 and not any(
                low <= canonical_number <= high for low, high in harmonizer.SWITCH_RANGES
            ):
                identical.append((source_residue, canonical_residue))
        source_fit = np.array([pair[0]["atoms"]["CA"] for pair in identical], dtype=float)
        canonical_fit = np.array([pair[1]["atoms"]["CA"] for pair in identical], dtype=float)
        rotation, translation, _ = harmonizer.kabsch(source_fit, canonical_fit)
        result[context] = partner_xyz @ rotation + translation
    return result


def residue_contacts(canonical_residues: list[dict], partner_xyz: np.ndarray) -> np.ndarray:
    cutoff_sq = CONTACT_CUTOFF_A * CONTACT_CUTOFF_A
    output = np.zeros(len(canonical_residues), dtype=np.int8)
    for index, residue in enumerate(canonical_residues):
        atoms = np.array(list(residue["atoms"].values()), dtype=float)
        if atoms.size == 0 or partner_xyz.size == 0:
            continue
        hit = False
        for start in range(0, len(partner_xyz), 2048):
            chunk = partner_xyz[start : start + 2048]
            distance_sq = ((atoms[:, None, :] - chunk[None, :, :]) ** 2).sum(axis=-1)
            if np.any(distance_sq <= cutoff_sq):
                hit = True
                break
        output[index] = int(hit)
    return output


def macro_statistic(magnitude: np.ndarray, contacts: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
    position_scores = np.full(magnitude.shape[0], np.nan, dtype=float)
    pair_counts = np.zeros(magnitude.shape[0], dtype=int)
    for position in range(magnitude.shape[0]):
        values = []
        for first, second in combinations(range(magnitude.shape[1]), 2):
            if contacts[position, first] == contacts[position, second]:
                continue
            contacting = first if contacts[position, first] else second
            noncontacting = second if contacts[position, first] else first
            values.append(magnitude[position, contacting] - magnitude[position, noncontacting])
        if values:
            position_scores[position] = float(np.mean(values))
            pair_counts[position] = len(values)
    finite = np.isfinite(position_scores)
    return float(np.mean(position_scores[finite])), position_scores, pair_counts


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--table4", required=True)
    parser.add_argument("--pdb-root", required=True)
    parser.add_argument("--harmonizer", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    table_path = Path(args.table4)
    pdb_root = Path(args.pdb_root)
    harmonizer = load_harmonizer(Path(args.harmonizer))
    if sha256(table_path) != "10dd1e5f2c32f1d7dd02c0da514dc12c32084659fe7d7e3f1df702c7eec5a4a3":
        raise RuntimeError("Table S4 hash mismatch")

    wt_sequence, effects, extraction = extract_effects(table_path)
    common = set.intersection(*(set(effects[context]) for context in ASSAYS))

    canonical_residues = harmonizer.parse_chain(pdb_root / "6VJJ.pdb", "A")
    mapping, mapping_meta = assay_to_structure_mapping(wt_sequence, harmonizer, canonical_residues)
    common = {
        mutation for mutation in common
        if mutation[0] in mapping and canonical_residues[mapping[mutation[0]]]["aa"] == mutation[1]
    }
    common_by_position: dict[int, list[tuple[int, str, str]]] = defaultdict(list)
    for mutation in sorted(common):
        common_by_position[mutation[0]].append(mutation)

    contexts = list(ASSAYS)
    scales = {}
    centered_medians = {}
    for context in contexts:
        values = np.array([effects[context][mutation] for mutation in sorted(common)], dtype=float)
        median = float(np.median(values))
        mad = float(np.median(np.abs(values - median)))
        scale = 1.4826 * mad
        if scale <= 1e-12:
            raise RuntimeError(f"degenerate MAD for {context}")
        centered_medians[context] = median
        scales[context] = scale

    partners = transformed_partners(pdb_root, harmonizer, canonical_residues)
    contact_by_context = {
        context: residue_contacts(canonical_residues, partners[context]) for context in contexts
    }

    positions = sorted(common_by_position)
    magnitude = np.zeros((len(positions), len(contexts)), dtype=float)
    raw_magnitude = np.zeros_like(magnitude)
    contacts = np.zeros_like(magnitude, dtype=np.int8)
    substitutions_per_position = []
    for p_index, position in enumerate(positions):
        mutations = common_by_position[position]
        substitutions_per_position.append(len(mutations))
        full_index = mapping[position]
        for c_index, context in enumerate(contexts):
            raw = np.array([effects[context][mutation] for mutation in mutations], dtype=float)
            raw_magnitude[p_index, c_index] = float(np.mean(np.abs(raw)))
            magnitude[p_index, c_index] = float(np.mean(np.abs(raw / scales[context])))
            contacts[p_index, c_index] = contact_by_context[context][full_index]

    observed, position_scores, pair_counts = macro_statistic(magnitude, contacts)
    eligible_mask = np.isfinite(position_scores)
    eligible_scores = position_scores[eligible_mask]
    eligible_positions = np.array(positions, dtype=int)[eligible_mask]

    rng = np.random.default_rng(BOOTSTRAP_SEED)
    bootstrap = np.empty(BOOTSTRAPS, dtype=float)
    for index in range(BOOTSTRAPS):
        bootstrap[index] = rng.choice(eligible_scores, size=len(eligible_scores), replace=True).mean()
    ci = np.quantile(bootstrap, [0.025, 0.975])

    permutation_rng = np.random.default_rng(PERMUTATION_SEED)
    null = np.empty(PERMUTATIONS, dtype=float)
    eligible_magnitude = magnitude[eligible_mask]
    eligible_contacts = contacts[eligible_mask]
    for index in range(PERMUTATIONS):
        permuted = np.empty_like(eligible_contacts)
        for context_index in range(eligible_contacts.shape[1]):
            permuted[:, context_index] = permutation_rng.permutation(eligible_contacts[:, context_index])
        null[index] = macro_statistic(eligible_magnitude, permuted)[0]
    p_value = float((1 + np.sum(null >= observed)) / (PERMUTATIONS + 1))

    raw_observed, _, _ = macro_statistic(raw_magnitude, contacts)
    passed = bool(
        len(eligible_scores) >= 10
        and observed > 0
        and float(ci[0]) > 0
        and p_value < 0.05
    )

    output = {
        "schema_version": 1,
        "status": "KRAS_STRUCTURAL_ENDPOINT_SIGNAL_PASS" if passed else "KRAS_STRUCTURAL_ENDPOINT_SIGNAL_FAIL",
        "novelty_claim": "NONE",
        "architecture_fit_performed": False,
        "source": {
            "table4_sha256": sha256(table_path),
            "contexts": contexts,
            "pdb_hashes": {f"{harmonizer.SPECS[c]['pdb']}.pdb": sha256(pdb_root / f"{harmonizer.SPECS[c]['pdb']}.pdb") for c in contexts},
        },
        "extraction": extraction,
        "mapping": mapping_meta,
        "cohort": {
            "common_canonical_mutations": len(common),
            "mapped_positions": len(positions),
            "eligible_contact_switch_positions": int(len(eligible_scores)),
            "eligible_positions": eligible_positions.tolist(),
            "substitutions_per_position_min": int(min(substitutions_per_position)),
            "substitutions_per_position_max": int(max(substitutions_per_position)),
        },
        "assay_scaling": {
            "formula": "block-WT-centered effect divided by 1.4826*MAD; no post-WT recentering",
            "raw_effect_medians_diagnostic_only": centered_medians,
            "scales": scales,
        },
        "contact_counts_over_mapped_positions": {
            context: int(contacts[:, index].sum()) for index, context in enumerate(contexts)
        },
        "primary": {
            "position_macro_contact_minus_noncontact_abs_scaled_effect": observed,
            "bootstrap_ci95": [float(ci[0]), float(ci[1])],
            "bootstrap_repeats": BOOTSTRAPS,
            "bootstrap_seed": BOOTSTRAP_SEED,
            "permutation_p_one_sided": p_value,
            "permutations": PERMUTATIONS,
            "permutation_seed": PERMUTATION_SEED,
            "raw_unscaled_position_macro_contact_minus_noncontact_abs_effect": raw_observed,
            "position_scores": {str(position): float(score) for position, score in zip(eligible_positions, eligible_scores)},
            "pair_counts": {str(position): int(count) for position, count in zip(positions, pair_counts) if count > 0},
        },
        "passed": passed,
        "decision": (
            "structural target-switch endpoint has measurable one-family KRAS signal; architecture development may proceed only under a separately frozen protocol"
            if passed
            else "do not fit a new structure-conditioned architecture on this KRAS endpoint under the current frozen route"
        ),
    }
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(output, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "status": output["status"],
        "cohort": output["cohort"],
        "contact_counts": output["contact_counts_over_mapped_positions"],
        "primary": {k: v for k, v in output["primary"].items() if k not in {"position_scores", "pair_counts"}},
        "decision": output["decision"],
    }, sort_keys=True))


if __name__ == "__main__":
    main()
