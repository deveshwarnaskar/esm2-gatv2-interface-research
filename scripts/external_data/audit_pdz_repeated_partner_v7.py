"""Deterministic V7 audit of repeated-partner PDZ mutation data.

This script verifies the two frozen Nature Communications 2026 supplementary
workbooks by SHA256, materializes exact same-substitution target-pair coverage,
and records only aggregate assay/QC statistics. It does not train or score a
model and it does not authorize family-generalization claims.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path
from statistics import mean, median

from openpyxl import load_workbook


EXPECTED_DATA2_SHA256 = "28c37b49e971397c266b1c522d52a18d804c7b760a21a735f368ef7f25ae852d"
EXPECTED_DATA5_SHA256 = "49e3bfacb44ba4206c8dba72d6e6202e38a97a90ec0d7ce4a270ba13bb36c1cc"
PINNED_CODE_REVISION = "657054dda770465c108869e2b68e7035713c14b4"

PAIRS = (
    {
        "id": "psd95_pdz2",
        "binder_uniprot": "P78352",
        "binder_name": "PSD95",
        "binder_domain": "PDZ2",
        "target_a_library": "psd95_pdz2_cript",
        "target_b_library": "psd95_pdz2_nmdar2a",
        "quality_library": "psd95_pdz2_abundance",
        "source_target_a_name": "CRIPT",
        "source_target_a_uniprot": "Q9P021",
        "source_target_b_name": "NMDAR2A",
        "source_target_b_uniprot": "Q00959",
    },
    {
        "id": "nherf3_pdz1",
        "binder_uniprot": "Q5T2W1",
        "binder_name": "NHERF3",
        "binder_domain": "PDZ1",
        "target_a_library": "nherf3_pdz1_dap-1",
        "target_b_library": "nherf3_pdz1_uhmk1",
        "quality_library": "nherf3_pdz1_abundance",
        # Preserve the source-table label rather than silently rewriting it
        # to match the shorthand used by the mutational-library identifier.
        "source_target_a_name": "DLGAP1/2/3/4",
        "source_target_a_uniprot": "Q9D415",
        "library_target_a_label": "dap-1",
        "source_target_b_name": "UHMK1",
        "source_target_b_uniprot": "Q8TAS1",
    },
)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def require_hash(path: Path, expected: str) -> str:
    observed = sha256(path)
    if observed != expected:
        raise ValueError(f"SHA256 mismatch for {path}: {observed} != {expected}")
    return observed


def table_rows(path: Path, sheet: str):
    wb = load_workbook(path, read_only=True, data_only=True)
    ws = wb[sheet]
    rows = ws.iter_rows(min_row=1, values_only=True)
    header = tuple(next(rows))
    index = {name: i for i, name in enumerate(header) if name is not None}
    return wb, index, rows


def pearson(xs, ys):
    if len(xs) != len(ys) or len(xs) < 2:
        return None
    mx, my = mean(xs), mean(ys)
    dx = [x - mx for x in xs]
    dy = [y - my for y in ys]
    sx = math.sqrt(sum(v * v for v in dx))
    sy = math.sqrt(sum(v * v for v in dy))
    if sx == 0 or sy == 0:
        return None
    return sum(a * b for a, b in zip(dx, dy)) / (sx * sy)


def quantile(values, q):
    ordered = sorted(values)
    if not ordered:
        return None
    if len(ordered) == 1:
        return ordered[0]
    x = (len(ordered) - 1) * q
    lo = int(math.floor(x))
    hi = int(math.ceil(x))
    if lo == hi:
        return ordered[lo]
    return ordered[lo] * (hi - x) + ordered[hi] * (x - lo)


def load_assay_design(path: Path):
    wb, idx, rows = table_rows(path, "tableS2")
    required = {
        "assay", "prot_id", "protein", "pdz domain", "aa_seq",
        "binding_partner", "uniprot_binding_partner",
    }
    missing = required - set(idx)
    if missing:
        raise ValueError(f"tableS2 missing required columns: {sorted(missing)}")
    out = []
    for row in rows:
        out.append(
            {
                "assay": row[idx["assay"]],
                "prot_id": row[idx["prot_id"]],
                "protein": row[idx["protein"]],
                "pdz_domain": row[idx["pdz domain"]],
                "aa_seq": row[idx["aa_seq"]],
                "binding_partner": row[idx["binding_partner"]],
                "uniprot_binding_partner": row[idx["uniprot_binding_partner"]],
            }
        )
    wb.close()
    return out


def load_ddg(path: Path):
    wb, idx, rows = table_rows(path, "tableS5")
    required = {"library", "assay", "WT_aa", "Pos", "Mut", "ddg"}
    missing = required - set(idx)
    if missing:
        raise ValueError(f"tableS5 missing required columns: {sorted(missing)}")
    libraries = defaultdict(dict)
    for row in rows:
        lib = str(row[idx["library"]])
        wt = str(row[idx["WT_aa"]])
        pos = int(row[idx["Pos"]])
        mut = str(row[idx["Mut"]])
        ddg = float(row[idx["ddg"]])
        key = (wt, pos, mut)
        if key in libraries[lib]:
            raise ValueError(f"duplicate mutation key in {lib}: {key}")
        libraries[lib][key] = ddg
    wb.close()
    return libraries


def find_binding_design(designs, binder_uniprot, binder_domain, target_name, target_uniprot):
    matches = [
        row for row in designs
        if str(row["assay"]).lower().startswith("binding")
        and row["prot_id"] == binder_uniprot
        and row["pdz_domain"] == binder_domain
        and row["binding_partner"] == target_name
        and row["uniprot_binding_partner"] == target_uniprot
    ]
    if len(matches) != 1:
        raise ValueError(
            f"expected exactly one binding-design row for "
            f"{binder_uniprot}/{binder_domain}/{target_name}/{target_uniprot}; got {len(matches)}"
        )
    return matches[0]


def summarize_pair(spec, designs, libraries):
    for lib in (spec["target_a_library"], spec["target_b_library"], spec["quality_library"]):
        if lib not in libraries:
            raise ValueError(f"required library missing from tableS5: {lib}")

    source_a = find_binding_design(
        designs, spec["binder_uniprot"], spec["binder_domain"],
        spec["source_target_a_name"], spec["source_target_a_uniprot"],
    )
    source_b = find_binding_design(
        designs, spec["binder_uniprot"], spec["binder_domain"],
        spec["source_target_b_name"], spec["source_target_b_uniprot"],
    )
    if source_a["aa_seq"] != source_b["aa_seq"]:
        raise ValueError(f"binder sequence differs between target contexts for {spec['id']}")

    a = libraries[spec["target_a_library"]]
    b = libraries[spec["target_b_library"]]
    q = libraries[spec["quality_library"]]
    shared = sorted(set(a) & set(b))
    quality_shared = [key for key in shared if key in q]
    if not shared:
        raise ValueError(f"no same-substitution target overlap for {spec['id']}")

    differential = [a[key] - b[key] for key in shared]
    abs_diff = [abs(x) for x in differential]
    qa = [q[key] for key in quality_shared]
    aa = [a[key] for key in quality_shared]
    bb = [b[key] for key in quality_shared]
    d_q = [a[key] - b[key] for key in quality_shared]

    return {
        "id": spec["id"],
        "binder": {
            "uniprot": spec["binder_uniprot"],
            "name": spec["binder_name"],
            "domain": spec["binder_domain"],
            "assayed_sequence_sha256": hashlib.sha256(source_a["aa_seq"].encode()).hexdigest(),
            "assayed_sequence_length": len(source_a["aa_seq"]),
        },
        "target_a": {
            "library": spec["target_a_library"],
            "source_name": spec["source_target_a_name"],
            "source_uniprot": spec["source_target_a_uniprot"],
            "row_count": len(a),
        },
        "target_b": {
            "library": spec["target_b_library"],
            "source_name": spec["source_target_b_name"],
            "source_uniprot": spec["source_target_b_uniprot"],
            "row_count": len(b),
        },
        "quality": {
            "library": spec["quality_library"],
            "row_count": len(q),
            "same_substitutions_with_quality": len(quality_shared),
            "pearson_quality_vs_target_a_ddg": pearson(qa, aa),
            "pearson_quality_vs_target_b_ddg": pearson(qa, bb),
            "pearson_quality_vs_target_differential": pearson(qa, d_q),
        },
        "same_substitution_multi_target": {
            "count": len(shared),
            "position_count": len({key[1] for key in shared}),
            "wt_aa_count": len({key[0] for key in shared}),
            "mutant_aa_count": len({key[2] for key in shared}),
        },
        "target_differential_ddg_kcal_per_mol": {
            "definition": "target_a_ddg_binding - target_b_ddg_binding for exact same WT, position, mutant",
            "mean": mean(differential),
            "sample_sd": (
                math.sqrt(sum((x - mean(differential)) ** 2 for x in differential) / (len(differential) - 1))
                if len(differential) > 1 else 0.0
            ),
            "median_abs": median(abs_diff),
            "q95_abs": quantile(abs_diff, 0.95),
            "count_abs_gt_0_2": sum(v > 0.2 for v in abs_diff),
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data2", type=Path, required=True)
    parser.add_argument("--data5", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    data2_hash = require_hash(args.data2, EXPECTED_DATA2_SHA256)
    data5_hash = require_hash(args.data5, EXPECTED_DATA5_SHA256)
    designs = load_assay_design(args.data2)
    libraries = load_ddg(args.data5)
    pairs = [summarize_pair(spec, designs, libraries) for spec in PAIRS]

    result = {
        "schema_version": 1,
        "date": "2026-10-08",
        "purpose": "score-blind public-source materialization and objective/alignment eligibility audit",
        "source": {
            "citation": "Seven complete comparative maps of allosteric mutations in a protein family, Nature Communications (2026)",
            "doi": "10.1038/s41467-026-71005-x",
            "code_repository": "https://github.com/lehner-lab/PDZ_homologs",
            "pinned_code_revision": PINNED_CODE_REVISION,
            "supplementary_data_2_sha256": data2_hash,
            "supplementary_data_5_sha256": data5_hash,
            "raw_accession": "ENA PRJEB90582",
            "structure_archive": "Zenodo 15978782",
        },
        "family_component": "pdz",
        "family_component_count": 1,
        "paired_binder_system_count": len(pairs),
        "pairs": pairs,
        "quality_interpretation": (
            "The source provides separate abundance/folding and binding free-energy terms. "
            "Target differencing is treated as an interaction-specific endpoint, not as a perfect "
            "measurement of folding/expression."
        ),
        "novelty_claim": "NONE",
        "protected_history": {
            "pr5": "untouched",
            "pr6": "untouched",
            "original_final_holdout": "sealed/exclusion-only",
        },
        "decision": (
            "PASS_FOR_ONE_FAMILY_ALIGNMENT_AND_OBJECTIVE_DRY_RUN_ONLY; "
            "NOT_SUFFICIENT_FOR_FAMILY_GENERALIZATION_EVIDENCE"
        ),
        "training_authorized": False,
    }

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "output": str(args.output),
        "data2_sha256": data2_hash,
        "data5_sha256": data5_hash,
        "pairs": [
            {
                "id": p["id"],
                "shared": p["same_substitution_multi_target"]["count"],
                "quality": p["quality"]["same_substitutions_with_quality"],
                "positions": p["same_substitution_multi_target"]["position_count"],
            }
            for p in pairs
        ],
        "decision": result["decision"],
    }, indent=2))


if __name__ == "__main__":
    main()
