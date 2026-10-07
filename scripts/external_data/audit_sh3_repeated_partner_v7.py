#!/usr/bin/env python3
"""Score-blind V7 audit of the Myo3/Myo5 SH3 repeated-partner DMS source."""
from __future__ import annotations

import argparse
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import openpyxl

EXPECTED_DATA2_SHA256 = "535875e32f7beeb294728610b98876317cb39c3d5af0666840b72aa496c18b7b"
EXPECTED_DATA3_SHA256 = "125d14ffd5d7f54a2ba60ed0113888d724fa1430365c47414ff5dde48c589149"
EXPECTED_PARTNERS = {"Aim21", "Arc18", "Bbc1", "Bzz1", "Lsb3", "Osh2", "Pan1", "Srv2"}
EXPECTED_BACKGROUNDS = {("MYO3", "Myo3"), ("MYO3", "Myo5"), ("MYO5", "Myo3"), ("MYO5", "Myo5")}
AA20 = set("ACDEFGHIKLMNPQRSTVWY")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def finite(x: Any) -> float | None:
    if x is None or x == "" or x == "NA":
        return None
    try:
        y = float(x)
    except (TypeError, ValueError):
        return None
    if y != y or y in (float("inf"), float("-inf")):
        return None
    return y


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--data2", required=True, type=Path)
    p.add_argument("--data3", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    args = p.parse_args()

    h2 = sha256(args.data2)
    h3 = sha256(args.data3)
    if h2 != EXPECTED_DATA2_SHA256:
        raise SystemExit(f"unexpected Supplementary Data 2 hash: {h2}")
    if h3 != EXPECTED_DATA3_SHA256:
        raise SystemExit(f"unexpected Supplementary Data 3 hash: {h3}")

    wb = openpyxl.load_workbook(args.data3, read_only=True, data_only=True)
    if wb.sheetnames != ["Sheet1"]:
        raise ValueError(f"unexpected sheets {wb.sheetnames}")
    sheet = wb["Sheet1"]
    rows = sheet.iter_rows(values_only=True)
    header = list(next(rows))
    idx = {name: i for i, name in enumerate(header) if name is not None}
    required = {
        "locus", "domain", "interaction", "position", "wt_aa", "mut_aa",
        "sequence_type", "dF1", "dF2", "dF3", "dF", "SE_dF", "classification",
    }
    missing = required.difference(idx)
    if missing:
        raise ValueError(f"missing columns: {sorted(missing)}")

    total = 0
    sequence_types: Counter[str] = Counter()
    classifications: Counter[str] = Counter()
    partner_rows: Counter[str] = Counter()
    background_partner_rows: Counter[tuple[str, str, str]] = Counter()
    wt_by_domain_position: dict[str, dict[int, str]] = defaultdict(dict)
    substitutions: dict[tuple[str, str], dict[tuple[int, str, str], dict[str, dict[str, float | None]]]] = defaultdict(lambda: defaultdict(dict))
    duplicate_rows = 0

    for row in rows:
        locus = str(row[idx["locus"]] or "").strip()
        domain = str(row[idx["domain"]] or "").strip()
        partner = str(row[idx["interaction"]] or "").strip()
        if not locus or not domain or not partner or row[idx["position"]] is None:
            continue
        pos = int(row[idx["position"]])
        wt = str(row[idx["wt_aa"]] or "").strip().upper()
        mut = str(row[idx["mut_aa"]] or "").strip().upper()
        st = str(row[idx["sequence_type"]] or "").strip()
        classification = str(row[idx["classification"]] or "").strip()
        total += 1
        sequence_types[st] += 1
        classifications[classification] += 1
        partner_rows[partner] += 1
        background_partner_rows[(locus, domain, partner)] += 1

        if wt not in AA20 or mut not in AA20:
            raise ValueError(f"noncanonical residue at {locus}/{domain}/{partner}/{pos}")
        old = wt_by_domain_position[domain].get(pos)
        if old is None:
            wt_by_domain_position[domain][pos] = wt
        elif old != wt:
            raise ValueError(f"inconsistent WT residue for {domain} position {pos}: {old}/{wt}")

        if st != "non-synonymous":
            continue
        if wt == mut:
            raise ValueError("non-synonymous row has WT == mutant")
        key = (pos, wt, mut)
        bg = (locus, domain)
        rec = {
            "dF1": finite(row[idx["dF1"]]),
            "dF2": finite(row[idx["dF2"]]),
            "dF3": finite(row[idx["dF3"]]),
            "dF": finite(row[idx["dF"]]),
            "SE_dF": finite(row[idx["SE_dF"]]),
            "classification": classification,
        }
        if partner in substitutions[bg][key]:
            duplicate_rows += 1
            if substitutions[bg][key][partner] != rec:
                raise ValueError(f"conflicting duplicate for {bg}/{key}/{partner}")
            continue
        substitutions[bg][key][partner] = rec

    observed_backgrounds = set(substitutions)
    if observed_backgrounds != EXPECTED_BACKGROUNDS:
        raise ValueError(f"background mismatch: {observed_backgrounds}")
    observed_partners = set(partner_rows)
    if observed_partners != EXPECTED_PARTNERS:
        raise ValueError(f"partner mismatch: {observed_partners}")

    domain_sequences: dict[str, str] = {}
    for domain, mapping in wt_by_domain_position.items():
        if set(mapping) != set(range(1, 60)):
            raise ValueError(f"{domain} does not have exactly positions 1..59")
        domain_sequences[domain] = "".join(mapping[i] for i in range(1, 60))

    background_summary: dict[str, Any] = {}
    theoretical_nonwt = 59 * 19
    for bg in sorted(substitutions):
        m = substitutions[bg]
        partners = sorted({p for targets in m.values() for p in targets})
        hist = Counter(len(v) for v in m.values())
        label = f"{bg[0]}__{bg[1]}"
        background_summary[label] = {
            "locus": bg[0],
            "domain": bg[1],
            "partner_count": len(partners),
            "partners": partners,
            "unique_exact_single_substitutions": len(m),
            "theoretical_complete_nonwt_substitutions": theoretical_nonwt,
            "mutated_positions": len({k[0] for k in m}),
            "same_substitution_measured_in_at_least_two_partners": sum(len(v) >= 2 for v in m.values()),
            "same_substitution_measured_in_all_eight_partners": sum(len(v) == 8 for v in m.values()),
            "partner_coverage_histogram": {str(k): hist[k] for k in sorted(hist)},
        }

    result = {
        "schema_version": 1,
        "date": "2026-10-08",
        "source": {
            "citation": "Dibyachintan et al., Nature Communications 16, 1530 (2025)",
            "doi": "10.1038/s41467-025-56597-0",
            "raw_sequencing": "SRA BioProject PRJNA1079703",
            "processed_code_archive": "Zenodo 10.5281/zenodo.14421909 and Landrylab/Dibyachintan_et_al_2024",
            "supplementary_data_2_sha256": h2,
            "supplementary_data_3_sha256": h3,
        },
        "score_blind": True,
        "model_outputs_read": False,
        "target_selection_used_assay_outcomes": False,
        "measurement": {
            "assay": "DHFR-PCA growth selection",
            "primary_processed_field": "dF",
            "semantics": "source-scaled functional effect: silent-like near 1, premature-stop-like near 0; not Kd or delta-delta-G",
            "biological_replicates": ["dF1", "dF2", "dF3"],
            "total_processed_rows": total,
            "sequence_type_counts": dict(sequence_types),
            "classification_counts": dict(classifications),
        },
        "physical_binder_sequences": domain_sequences,
        "backgrounds": background_summary,
        "qc": {
            "background_count": len(observed_backgrounds),
            "partner_count": len(observed_partners),
            "duplicate_mutation_partner_rows": duplicate_rows,
            "all_domains_have_positions_1_to_59": True,
        },
        "structure_status": {
            "pinned_binder_structure": "PDB 1RUW (Myo3 SH3) is cited by the source for functional-score mapping",
            "partner_complexes": "not yet pinned for the eight assay partners",
            "primary_target_geometry_branch": "NOT_AUTHORIZED_PENDING_PROSPECTIVE_COMPLEX_STRUCTURE_PROVENANCE_AND_MAPPING",
        },
        "family_count": {
            "provisional_component": "sh3_myo3_myo5",
            "independent_outer_family_components_contributed": 1,
            "note": "Myo3 and Myo5 are homologous paralogs and all four backgrounds remain one transitive SH3-family component",
        },
        "decision": "PASS_FOR_ONE_FAMILY_REPEATED_PARTNER_MEASUREMENT_MAPPING; GEOMETRY_BRANCH_PENDING",
        "novelty_claim": "NONE",
    }

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
