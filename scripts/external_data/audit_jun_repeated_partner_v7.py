#!/usr/bin/env python3
"""Score-blind V7 materialization audit for the JUN repeated-partner source.

This script verifies pinned source hashes, reconstructs exact JUN single-amino-acid
substitutions across quantified bZIP partners, and records a provenance-selected
subset of targets for which the source paper deposited AF2-multimer complexes.
It does not read any model predictions or choose targets based on assay outcomes.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from collections import defaultdict
from pathlib import Path
from typing import Any

import openpyxl

EXPECTED_DATA3_SHA256 = "05a1bb524290bd5f9c85c3cb6db6654f831b7207e397feca7fdd2cbf59b7f236"
EXPECTED_TABLE1_SHA256 = "681c0b921564964edd05b3fcfcd04260784908d725593bdfcc722cd2c05fa2da"
PINNED_CODE_REVISION = "7f8eb6e6a55da5c96be49082e0ac23179db809e3"
AA20 = set("ACDEFGHIKLMNPQRSTVWY")
STRUCTURE_TARGETS = {
    "FOS": "ma-umsl9",
    "JUN": "ma-pvzu3",
    "BATF2": "ma-dv38s",
    "MAF": "ma-stsaw",
    "DDIT3": "ma-fruyw",
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def finite_or_none(x: Any) -> float | None:
    if x is None or x == "" or x == "NA":
        return None
    try:
        y = float(x)
    except (TypeError, ValueError):
        return None
    if y != y or y in (float("inf"), float("-inf")):
        return None
    return y


def load_partner_table(path: Path) -> dict[str, str]:
    partners: dict[str, str] = {}
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            name = (row.get("Name") or "").strip()
            seq = (row.get("aa sequence") or "").strip().upper()
            if not name or not seq:
                continue
            if any(a not in AA20 for a in seq):
                raise ValueError(f"noncanonical partner sequence for {name}")
            if name in partners and partners[name] != seq:
                raise ValueError(f"conflicting partner sequence for {name}")
            partners[name] = seq
    if "JUN" not in partners:
        raise ValueError("JUN missing from partner table")
    return partners


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data3", required=True, type=Path)
    parser.add_argument("--partner-table", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    data_hash = sha256(args.data3)
    table_hash = sha256(args.partner_table)
    if data_hash != EXPECTED_DATA3_SHA256:
        raise SystemExit(f"unexpected Supplementary Data 3 hash: {data_hash}")
    if table_hash != EXPECTED_TABLE1_SHA256:
        raise SystemExit(f"unexpected partner table hash: {table_hash}")

    partners = load_partner_table(args.partner_table)
    wt_jun = partners["JUN"]
    jun_len = len(wt_jun)

    workbook = openpyxl.load_workbook(args.data3, read_only=True, data_only=True)
    if workbook.sheetnames != ["Supplementary Data 2"]:
        raise ValueError(f"unexpected sheets: {workbook.sheetnames}")
    sheet = workbook[workbook.sheetnames[0]]
    rows = sheet.iter_rows(values_only=True)
    headers = list(next(rows))
    index = {name: i for i, name in enumerate(headers)}

    required = {
        "aa_seq", "bZ", "STOP", "filt", "fitness", "sigma", "id",
        "ddG_mut", "ddG_bZ", "rel", "glob", "spe", "WT",
    }
    missing = required.difference(index)
    if missing:
        raise ValueError(f"missing required columns: {sorted(missing)}")

    quantified_partners: set[str] = set()
    wt_rows: dict[str, int] = defaultdict(int)
    mutation_targets: dict[tuple[int, str, str], dict[str, dict[str, float | None]]] = defaultdict(dict)

    total_rows = 0
    qc_rows = 0
    malformed_prefix = 0
    non_single_jun_qc_rows = 0
    duplicate_mutation_partner_rows = 0
    library_site_to_sequence_position: dict[str, int] = {}

    for row in rows:
        total_rows += 1
        if bool(row[index["filt"]]) or bool(row[index["STOP"]]):
            continue
        qc_rows += 1

        partner = str(row[index["bZ"]] or "").strip()
        if not partner:
            raise ValueError("QC row without bZ partner")
        if partner not in partners:
            raise ValueError(f"QC partner {partner!r} missing from sequence table")
        quantified_partners.add(partner)

        encoded = str(row[index["aa_seq"]] or "").strip().upper()
        if len(encoded) < jun_len:
            malformed_prefix += 1
            continue
        jun_seq = encoded[:jun_len]
        if any(a not in AA20 for a in jun_seq):
            malformed_prefix += 1
            continue

        diffs = [(i, wt_jun[i], jun_seq[i]) for i in range(jun_len) if wt_jun[i] != jun_seq[i]]
        if not diffs:
            wt_rows[partner] += 1
            continue
        if len(diffs) != 1:
            non_single_jun_qc_rows += 1
            continue

        i0, wt, mut = diffs[0]
        key = (i0 + 1, wt, mut)
        row_id = str(row[index["id"]] or "")
        if row_id:
            import re
            m = re.match(r"^(\d+[a-zA-Z])([A-Z])$", row_id)
            if m is not None:
                library_site = m.group(1)
                mapped = library_site_to_sequence_position.get(library_site)
                if mapped is None:
                    library_site_to_sequence_position[library_site] = i0 + 1
                elif mapped != i0 + 1:
                    raise ValueError(
                        f"inconsistent library-site mapping for {library_site}: "
                        f"{mapped} vs {i0 + 1}"
                    )

        record = {
            "fitness": finite_or_none(row[index["fitness"]]),
            "sigma": finite_or_none(row[index["sigma"]]),
            "ddG_mut": finite_or_none(row[index["ddG_mut"]]),
            "ddG_bZ": finite_or_none(row[index["ddG_bZ"]]),
            "rel": finite_or_none(row[index["rel"]]),
            "glob": finite_or_none(row[index["glob"]]),
            "spe": finite_or_none(row[index["spe"]]),
        }
        if partner in mutation_targets[key]:
            duplicate_mutation_partner_rows += 1
            prev = mutation_targets[key][partner]
            if prev != record:
                raise ValueError(f"conflicting duplicate row for {key} / {partner}")
            continue
        mutation_targets[key][partner] = record

    quantified_sorted = sorted(quantified_partners)
    if len(quantified_sorted) != 52:
        raise ValueError(f"expected 52 quantified partners, got {len(quantified_sorted)}")

    for partner in quantified_sorted:
        if wt_rows.get(partner, 0) != 1:
            raise ValueError(f"expected exactly one WT JUN row for {partner}, got {wt_rows.get(partner, 0)}")

    target_count_hist: dict[int, int] = defaultdict(int)
    positions: set[int] = set()
    mutant_aas: set[str] = set()
    for (pos, wt, mut), target_rows in mutation_targets.items():
        target_count_hist[len(target_rows)] += 1
        positions.add(pos)
        mutant_aas.add(mut)

    at_least_two = [k for k, v in mutation_targets.items() if len(v) >= 2]
    all_quantified = [k for k, v in mutation_targets.items() if len(v) == len(quantified_sorted)]

    structure_target_names = [t for t in STRUCTURE_TARGETS if t in quantified_partners]
    if set(structure_target_names) != set(STRUCTURE_TARGETS):
        raise ValueError("not all provenance-selected structure targets are quantified")

    pairwise_shared: dict[str, int] = {}
    for i, t1 in enumerate(structure_target_names):
        for t2 in structure_target_names[i + 1:]:
            n = sum(t1 in d and t2 in d for d in mutation_targets.values())
            pairwise_shared[f"{t1}__{t2}"] = n

    structure_coverage_hist: dict[int, int] = defaultdict(int)
    for d in mutation_targets.values():
        n = sum(t in d for t in structure_target_names)
        structure_coverage_hist[n] += 1

    structure_ge2 = sum(
        sum(t in d for t in structure_target_names) >= 2
        for d in mutation_targets.values()
    )
    structure_all5 = sum(
        all(t in d for t in structure_target_names)
        for d in mutation_targets.values()
    )

    per_target_single_substitutions = {
        target: sum(target in d for d in mutation_targets.values())
        for target in quantified_sorted
    }

    result = {
        "schema_version": 1,
        "date": "2026-10-08",
        "source": {
            "citation": "Bendel et al., Nature Communications 15, 8868 (2024)",
            "doi": "10.1038/s41467-024-53195-4",
            "code_repository": "gdiss/JUN_specificity",
            "code_revision": PINNED_CODE_REVISION,
            "raw_sequencing": "GEO GSE245326",
            "supplementary_data_3_sha256": data_hash,
            "partner_sequence_table_sha256": table_hash,
        },
        "score_blind": True,
        "model_outputs_read": False,
        "target_selection_used_assay_outcomes": False,
        "physical_sequence_mapping": {
            "jun_wt_sequence": wt_jun,
            "jun_sequence_length": jun_len,
            "partner_sequence_source": "000-data/TableS1_wt_partners_barcodes.txt",
            "warning": (
                "Workbook bZ_aa_seq is a dummy target code, not the physical partner sequence. "
                "Physical target sequences are taken from the pinned TableS1 file."
            ),
        },
        "qc": {
            "workbook_total_rows": total_rows,
            "qc_rows_filt_false_stop_false": qc_rows,
            "quantified_partner_count": len(quantified_sorted),
            "wt_rows_per_partner_all_exactly_one": True,
            "malformed_jun_prefix_rows": malformed_prefix,
            "non_single_jun_qc_rows": non_single_jun_qc_rows,
            "duplicate_mutation_partner_rows": duplicate_mutation_partner_rows,
            "library_site_count": len(library_site_to_sequence_position),
            "library_site_to_jun_sequence_position": {
                key: library_site_to_sequence_position[key]
                for key in sorted(
                    library_site_to_sequence_position,
                    key=lambda x: (int(x[:-1]), x[-1]),
                )
            },
            "library_id_note": (
                "The source id uses a library-site code such as 1a/1b; its numeric prefix "
                "is not the canonical JUN sequence position. Mapping is inferred only from "
                "the observed one-AA sequence difference and checked for consistency."
            ),
        },
        "single_substitution_coverage": {
            "unique_exact_jun_single_substitutions": len(mutation_targets),
            "mutated_positions": len(positions),
            "mutant_amino_acids_seen": "".join(sorted(mutant_aas)),
            "same_substitution_measured_in_at_least_two_partners": len(at_least_two),
            "same_substitution_measured_in_all_52_partners": len(all_quantified),
            "partner_count_histogram": {
                str(k): target_count_hist[k] for k in sorted(target_count_hist)
            },
            "per_partner_single_substitution_counts": per_target_single_substitutions,
        },
        "structure_provenance_subset": {
            "selection_rule": (
                "all five target contexts for which the source paper deposited AF2-multimer "
                "JUN/partner complex models; no assay-effect or model-score selection"
            ),
            "targets": STRUCTURE_TARGETS,
            "target_count": len(structure_target_names),
            "pairwise_shared_exact_substitution_counts": pairwise_shared,
            "exact_substitutions_measured_in_at_least_two_structure_targets": structure_ge2,
            "exact_substitutions_measured_in_all_five_structure_targets": structure_all5,
            "structure_target_coverage_histogram": {
                str(k): structure_coverage_hist[k] for k in sorted(structure_coverage_hist)
            },
            "status": "MEASUREMENT_MAPPING_PASS_STRUCTURE_BYTES_AND_FIXED_BACKBONE_HARMONIZATION_PENDING",
        },
        "family_count": {
            "provisional_component": "bzip_jun",
            "independent_outer_family_components_contributed": 1,
        },
        "decision": (
            "PASS_FOR_ONE_FAMILY_REPEATED_PARTNER_MEASUREMENT_MAPPING; "
            "PRIMARY_STRUCTURE_RESIDUAL_USE_REMAINS_GATED_ON_PINNED MODELARCHIVE BYTES, "
            "FIXED_CANONICAL_JUN_BACKBONE MAPPING, AND STRUCTURE QC"
        ),
        "novelty_claim": "NONE",
    }

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
