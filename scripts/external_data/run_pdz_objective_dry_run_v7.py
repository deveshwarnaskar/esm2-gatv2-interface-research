"""Training-only PDZ objective/alignment dry run for the frozen V7 mechanism.

No model is fit and no held-out performance is reported. The script verifies
amino-acid indexing, 1-based source positions, WT identity, target centering,
quality-label separation, and the source-to-model sign convention on the
byte-pinned PDZ workbooks.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from collections import defaultdict
from pathlib import Path

import torch
from openpyxl import load_workbook

from interface_esm.baselines import AA_ORDER
from interface_esm.counterfactual_residual import (
    center_across_targets,
    target_differential_score,
)


EXPECTED_DATA2_SHA256 = "28c37b49e971397c266b1c522d52a18d804c7b760a21a735f368ef7f25ae852d"
EXPECTED_DATA5_SHA256 = "49e3bfacb44ba4206c8dba72d6e6202e38a97a90ec0d7ce4a270ba13bb36c1cc"

PAIRS = (
    {
        "id": "psd95_pdz2",
        "binder_uniprot": "P78352",
        "binder_domain": "PDZ2",
        "target_a_library": "psd95_pdz2_cript",
        "target_b_library": "psd95_pdz2_nmdar2a",
        "quality_library": "psd95_pdz2_abundance",
        "target_a_name": "CRIPT",
        "target_a_uniprot": "Q9P021",
        "target_b_name": "NMDAR2A",
        "target_b_uniprot": "Q00959",
    },
    {
        "id": "nherf3_pdz1",
        "binder_uniprot": "Q5T2W1",
        "binder_domain": "PDZ1",
        "target_a_library": "nherf3_pdz1_dap-1",
        "target_b_library": "nherf3_pdz1_uhmk1",
        "quality_library": "nherf3_pdz1_abundance",
        "target_a_name": "DLGAP1/2/3/4",
        "target_a_uniprot": "Q9D415",
        "target_b_name": "UHMK1",
        "target_b_uniprot": "Q8TAS1",
    },
)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_hash(path: Path, expected: str) -> str:
    observed = sha256(path)
    if observed != expected:
        raise ValueError(f"source hash mismatch: {path} {observed} != {expected}")
    return observed


def load_designs(path: Path):
    wb = load_workbook(path, read_only=True, data_only=True)
    ws = wb["tableS2"]
    rows = ws.iter_rows(values_only=True)
    header = next(rows)
    idx = {name: i for i, name in enumerate(header) if name is not None}
    required = {
        "assay", "prot_id", "pdz domain", "aa_seq",
        "binding_partner", "uniprot_binding_partner",
    }
    missing = required - set(idx)
    if missing:
        raise ValueError(f"tableS2 missing columns: {sorted(missing)}")
    out = []
    for row in rows:
        out.append({
            "assay": row[idx["assay"]],
            "prot_id": row[idx["prot_id"]],
            "pdz_domain": row[idx["pdz domain"]],
            "aa_seq": row[idx["aa_seq"]],
            "binding_partner": row[idx["binding_partner"]],
            "uniprot_binding_partner": row[idx["uniprot_binding_partner"]],
        })
    wb.close()
    return out


def load_ddg(path: Path):
    wb = load_workbook(path, read_only=True, data_only=True)
    ws = wb["tableS5"]
    rows = ws.iter_rows(values_only=True)
    header = next(rows)
    idx = {name: i for i, name in enumerate(header) if name is not None}
    required = {"library", "WT_aa", "Pos", "Mut", "ddg"}
    missing = required - set(idx)
    if missing:
        raise ValueError(f"tableS5 missing columns: {sorted(missing)}")
    out = defaultdict(dict)
    for row in rows:
        lib = str(row[idx["library"]])
        key = (str(row[idx["WT_aa"]]), int(row[idx["Pos"]]), str(row[idx["Mut"]]))
        if key in out[lib]:
            raise ValueError(f"duplicate mutation key in {lib}: {key}")
        out[lib][key] = float(row[idx["ddg"]])
    wb.close()
    return out


def find_sequence(designs, spec, target_name, target_uniprot):
    rows = [
        row for row in designs
        if str(row["assay"]).lower().startswith("binding")
        and row["prot_id"] == spec["binder_uniprot"]
        and row["pdz_domain"] == spec["binder_domain"]
        and row["binding_partner"] == target_name
        and row["uniprot_binding_partner"] == target_uniprot
    ]
    if len(rows) != 1:
        raise ValueError(f"expected one source-design row for {spec['id']} / {target_name}; got {len(rows)}")
    return rows[0]["aa_seq"]


def dry_run_pair(spec, designs, assays):
    seq_a = find_sequence(designs, spec, spec["target_a_name"], spec["target_a_uniprot"])
    seq_b = find_sequence(designs, spec, spec["target_b_name"], spec["target_b_uniprot"])
    if seq_a != seq_b:
        raise ValueError(f"binder sequence changes across target contexts for {spec['id']}")
    sequence = seq_a

    a = assays[spec["target_a_library"]]
    b = assays[spec["target_b_library"]]
    quality = assays[spec["quality_library"]]
    shared = sorted(set(a) & set(b))
    if not shared:
        raise ValueError(f"no paired substitutions for {spec['id']}")

    wt_mismatches = []
    missing_quality = []
    index_failures = []
    differential_failures = []
    centering_failures = []
    beneficial_sign_examples = 0

    # The paper explicitly treats ΔΔGb < 0 as affinity-increasing. The
    # architecture residual uses larger values as larger amino-acid preference,
    # so the measured utility adapter is utility_shift = -ΔΔGb.
    for wt, pos1, mut in shared:
        if not (1 <= pos1 <= len(sequence)) or sequence[pos1 - 1] != wt:
            wt_mismatches.append((wt, pos1, mut, sequence[pos1 - 1] if 1 <= pos1 <= len(sequence) else None))
            continue
        if wt not in AA_ORDER or mut not in AA_ORDER:
            index_failures.append((wt, pos1, mut))
            continue
        if (wt, pos1, mut) not in quality:
            missing_quality.append((wt, pos1, mut))

        pos0 = pos1 - 1
        wt_token = AA_ORDER.index(wt)
        mut_token = AA_ORDER.index(mut)

        # Construct an oracle-like two-target residual tensor only to verify
        # the executable objective mapping. This is NOT a trained/predictive
        # model and its values are not used as a performance result.
        residuals = torch.zeros((2, len(sequence), 20), dtype=torch.float64)
        residuals[0, pos0, mut_token] = -a[(wt, pos1, mut)]
        residuals[1, pos0, mut_token] = -b[(wt, pos1, mut)]
        # WT mutation utility is zero by definition for the source ΔΔG.
        centered = center_across_targets(residuals)

        weighted_mean = centered.mean(dim=0)
        if not torch.allclose(weighted_mean, torch.zeros_like(weighted_mean), atol=1e-12, rtol=0):
            centering_failures.append((wt, pos1, mut))

        positions = torch.tensor([pos0], dtype=torch.long)
        wt_tokens = torch.tensor([wt_token], dtype=torch.long)
        mut_tokens = torch.tensor([mut_token], dtype=torch.long)
        predicted_mapping = target_differential_score(
            centered[0], centered[1], positions, wt_tokens, mut_tokens
        ).item()
        measured_utility_differential = (-a[(wt, pos1, mut)]) - (-b[(wt, pos1, mut)])
        if abs(predicted_mapping - measured_utility_differential) > 1e-10:
            differential_failures.append(
                (wt, pos1, mut, predicted_mapping, measured_utility_differential)
            )

        if a[(wt, pos1, mut)] < 0 or b[(wt, pos1, mut)] < 0:
            beneficial_sign_examples += 1

    if wt_mismatches or index_failures or differential_failures or centering_failures:
        raise ValueError(
            f"{spec['id']} dry-run failed: "
            f"wt_mismatches={len(wt_mismatches)}, index_failures={len(index_failures)}, "
            f"differential_failures={len(differential_failures)}, "
            f"centering_failures={len(centering_failures)}"
        )

    return {
        "id": spec["id"],
        "sequence_length": len(sequence),
        "sequence_sha256": hashlib.sha256(sequence.encode()).hexdigest(),
        "shared_exact_substitutions": len(shared),
        "quality_covered_substitutions": len(shared) - len(missing_quality),
        "missing_quality_substitutions": len(missing_quality),
        "wt_sequence_alignment_failures": len(wt_mismatches),
        "aa_order_index_failures": len(index_failures),
        "target_centering_failures": len(centering_failures),
        "target_differential_mapping_failures": len(differential_failures),
        "substitutions_with_at_least_one_affinity_increasing_ddg": beneficial_sign_examples,
        "source_sign_adapter": {
            "source": "negative DeltaDeltaG_b is affinity-increasing",
            "model_utility_shift": "-DeltaDeltaG_b",
            "target_differential": "(-ddg_target_a) - (-ddg_target_b) = ddg_target_b - ddg_target_a",
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data2", type=Path, required=True)
    parser.add_argument("--data5", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    data2_hash = verify_hash(args.data2, EXPECTED_DATA2_SHA256)
    data5_hash = verify_hash(args.data5, EXPECTED_DATA5_SHA256)
    designs = load_designs(args.data2)
    assays = load_ddg(args.data5)
    pair_results = [dry_run_pair(spec, designs, assays) for spec in PAIRS]

    result = {
        "schema_version": 1,
        "date": "2026-10-08",
        "mode": "training_only_objective_alignment_dry_run",
        "model_fit": False,
        "held_out_performance_reported": False,
        "novelty_claim": "NONE",
        "source_hashes": {
            "supplementary_data_2_sha256": data2_hash,
            "supplementary_data_5_sha256": data5_hash,
        },
        "aa_order": AA_ORDER,
        "source_semantics": {
            "ddg_f": "source-inferred change in folding free energy; kept as separate quality label",
            "ddg_b": "source-inferred change in binding free energy",
            "affinity_increasing_rule": "ddg_b < 0",
            "model_preference_adapter": "measured target utility shift = -ddg_b",
        },
        "pairs": pair_results,
        "checks": {
            "all_source_positions_map_to_assayed_wt_sequence": all(
                p["wt_sequence_alignment_failures"] == 0 for p in pair_results
            ),
            "all_wt_and_mutant_amino_acids_map_to_repository_AA_ORDER": all(
                p["aa_order_index_failures"] == 0 for p in pair_results
            ),
            "across_target_centering_has_zero_panel_mean": all(
                p["target_centering_failures"] == 0 for p in pair_results
            ),
            "target_differential_helper_matches_source_utility_sign_convention": all(
                p["target_differential_mapping_failures"] == 0 for p in pair_results
            ),
            "quality_labels_kept_separate": all(
                p["missing_quality_substitutions"] == 0 for p in pair_results
            ),
        },
        "decision": (
            "DRY_RUN_PASS_FOR_OBJECTIVE_AND_ALIGNMENT_MECHANICS_ONLY; "
            "NO_MODEL_PERFORMANCE_OR_FAMILY_GENERALIZATION_CLAIM"
        ),
        "training_authorized_beyond_this_dry_run": False,
        "protected_history": {
            "pr5": "untouched",
            "pr6": "untouched",
            "original_final_holdout": "sealed/exclusion-only",
        },
    }

    if not all(result["checks"].values()):
        raise ValueError(f"dry-run checks failed: {result['checks']}")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "output": str(args.output),
        "checks": result["checks"],
        "pairs": [
            (p["id"], p["shared_exact_substitutions"], p["quality_covered_substitutions"])
            for p in pair_results
        ],
        "decision": result["decision"],
    }, indent=2))


if __name__ == "__main__":
    main()
