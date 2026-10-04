"""Run the predeclared Dockground matched-pose CA-ProteinMPNN kill-test pilot.

Phase 1 performs all physical curation without constructing ProteinMPNN. Only
after the first ``max_successful`` hash-ranked complexes pass the frozen geometry
rules is the paired-pose manifest written and the inverse-folding baseline scored.
No model probability can influence inclusion or wrong-pose selection.
"""
from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass, replace
import hashlib
import io
import json
from pathlib import Path
import tarfile

import torch
from Bio.Data.PDBData import protein_letters_3to1
from Bio.PDB import PDBParser

from interface_esm.baselines import AA_ORDER
from interface_esm.data.alignment import AlignedChain
from interface_esm.data.pinder import PinderPair
from interface_esm.dockground import (
    canonicalize_wrong_target,
    interface_stats,
    minimum_pair_distance,
    select_wrong_pose,
)
from interface_esm.intervention import score_target_pose_intervention
from interface_esm.proteinmpnn import (
    ProteinMPNNBackboneChain,
    ProteinMPNNBackboneConditional,
    ProteinMPNNConditional,
)


PROTOCOL = {
    "dataset": "Dockground X-ray Unbound Docking Decoys Set 2",
    "near_native_model_index_1based": 1,
    "interface_cutoff_angstrom": 8.0,
    "minimum_wrong_ligand_rmsd_angstrom": 10.0,
    "minimum_interchain_heavy_distance_angstrom": 1.5,
    "wrong_ligand_rigid_fit_tolerance_angstrom": 0.01,
    "interface_count_fraction_low": 0.5,
    "interface_count_fraction_high": 1.5,
    "minimum_interface_residues_each_partner": 5,
    "wrong_pose_selection": (
        "minimum normalized mismatch in target interface count, binder interface "
        "count, and CA contact-pair count; tie by lowest model index"
    ),
    "design_mask": "binder residues with any target CA within 8A in G+ only",
    "scoring": "strict binder-only vs G+ vs matched G- with identical binder labels/mask",
}


@dataclass
class Prepared:
    pair: PinderPair
    wrong_pair: PinderPair
    binder_mask: torch.Tensor
    manifest_row: dict


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def canonical_json(value) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def _extract_nested_pdbs(path: Path, pdb_id: str) -> tuple[bytes, bytes]:
    with tarfile.open(path, "r:gz") as archive:
        files = [m for m in archive.getmembers() if m.isfile()]
        receptor = [m for m in files if m.name.endswith(f"/{pdb_id}_u1.pdb")]
        decoys = [m for m in files if m.name.endswith(f"/{pdb_id}_u2_decoys.pdb")]
        if len(receptor) != 1 or len(decoys) != 1:
            raise ValueError("nested Dockground tar must contain one u1 and one u2_decoys PDB")
        r_handle = archive.extractfile(receptor[0])
        d_handle = archive.extractfile(decoys[0])
        if r_handle is None or d_handle is None:
            raise ValueError("failed to extract Dockground PDB member")
        return r_handle.read(), d_handle.read()


def _parse_models(data: bytes, label: str):
    parser = PDBParser(QUIET=True, PERMISSIVE=False)
    structure = parser.get_structure(label, io.StringIO(data.decode("ascii", "strict")))
    return list(structure)


def _residues(model):
    chains = list(model)
    if len(chains) != 1:
        raise ValueError("single-chain queue entry resolved to multiple PDB chains")
    rows = []
    for residue in chains[0]:
        if residue.id[0] != " ":
            continue
        if residue.is_disordered() or residue.resname not in protein_letters_3to1:
            raise ValueError("noncanonical or disordered polymer residue")
        rows.append(residue)
    if not rows:
        raise ValueError("empty canonical protein chain")
    return rows


def _atom_key(residue, atom):
    return (int(residue.id[1]), residue.id[2].strip(), atom.name)


def _heavy(model) -> tuple[tuple, torch.Tensor]:
    keys = []
    coords = []
    for residue in _residues(model):
        for atom in residue:
            if atom.element == "H":
                continue
            if atom.is_disordered():
                raise ValueError("disordered heavy atom")
            keys.append(_atom_key(residue, atom))
            coords.append(atom.coord.copy())
    return tuple(keys), torch.as_tensor(coords, dtype=torch.float64)


def _ca(model) -> torch.Tensor:
    rows = _residues(model)
    if any("CA" not in residue for residue in rows):
        raise ValueError("missing CA atom in Dockground chain")
    return torch.as_tensor([r["CA"].coord.copy() for r in rows], dtype=torch.float64)


def _aligned(model) -> ProteinMPNNBackboneChain:
    rows = _residues(model)
    sequence = "".join(protein_letters_3to1[r.resname] for r in rows)
    residue_ids = tuple((int(r.id[1]), r.id[2].strip()) for r in rows)
    xyz4 = torch.zeros(len(rows), 4, 3, dtype=torch.float32)
    mask4 = torch.zeros(len(rows), 4, dtype=torch.bool)
    for i, residue in enumerate(rows):
        for j, name in enumerate(("N", "CA", "C", "O")):
            if name in residue:
                xyz4[i, j] = torch.as_tensor(residue[name].coord.copy())
                mask4[i, j] = True
    result = ProteinMPNNBackboneChain(
        sequence, residue_ids, xyz4[:, :3].clone(), mask4[:, :3].clone(),
        xyz4, mask4,
    )
    result.validate()
    return result


def _design_mask(target, binder) -> torch.Tensor:
    valid_t = target.atom_mask[:, 1]
    valid_b = binder.atom_mask[:, 1]
    if not valid_t.any() or not valid_b.any():
        raise ValueError("CA coordinates required on both partners")
    contacts = torch.cdist(target.backbone[valid_t, 1], binder.backbone[valid_b, 1]) < 8.0
    valid_b_indices = valid_b.nonzero().flatten()
    mask = torch.zeros(len(binder.sequence), dtype=torch.bool)
    mask[valid_b_indices[contacts.any(0)]] = True
    if int(mask.sum()) < PROTOCOL["minimum_interface_residues_each_partner"]:
        raise ValueError("fewer than five G+ binder interface residues")
    return mask


def _ncco_pair_minima(pair: PinderPair, wrong_pair: PinderPair) -> tuple[float, float]:
    """Minimum inter-chain N/CA/C/O distances for G+ and G-.

    This is a score-blind model-input plausibility check for full-backbone
    ProteinMPNN. Missing backbone atoms are excluded rather than invented.
    """
    for chain in (pair.target, pair.binder, wrong_pair.target, wrong_pair.binder):
        if not hasattr(chain, "backbone4") or not hasattr(chain, "atom4_mask"):
            raise TypeError("N/CA/C/O plausibility requires full-backbone chains")
        chain.validate()
    binder = pair.binder.backbone4[pair.binder.atom4_mask]
    native_target = pair.target.backbone4[pair.target.atom4_mask]
    wrong_target = wrong_pair.target.backbone4[wrong_pair.target.atom4_mask]
    return (minimum_pair_distance(native_target, binder),
            minimum_pair_distance(wrong_target, binder))


def prepare_complex(nested_tar: Path, queue_row: dict) -> Prepared:
    pdb_id = queue_row["bound_pdb"].lower()
    receptor_bytes, decoy_bytes = _extract_nested_pdbs(nested_tar, pdb_id)
    receptor_models = _parse_models(receptor_bytes, f"{pdb_id}_u1")
    ligand_models = _parse_models(decoy_bytes, f"{pdb_id}_u2")
    if len(receptor_models) != 1 or len(ligand_models) != 100:
        raise ValueError("expected one receptor model and exactly 100 ligand poses")
    target_model = receptor_models[0]
    reference_model = ligand_models[0]

    target_keys, target_heavy = _heavy(target_model)
    reference_keys, reference_heavy = _heavy(reference_model)
    target_ca = _ca(target_model)
    reference_ca = _ca(reference_model)
    candidates = []
    candidate_heavy = {}
    for model_index, model in enumerate(ligand_models[1:], start=2):
        keys, heavy = _heavy(model)
        if keys != reference_keys:
            continue
        ca = _ca(model)
        candidates.append((model_index, heavy, ca))
        candidate_heavy[model_index] = heavy

    chosen = select_wrong_pose(
        target_heavy, target_ca, reference_heavy, reference_ca, candidates,
        interface_cutoff=PROTOCOL["interface_cutoff_angstrom"],
        minimum_ligand_rmsd=PROTOCOL["minimum_wrong_ligand_rmsd_angstrom"],
        minimum_heavy_distance=PROTOCOL["minimum_interchain_heavy_distance_angstrom"],
        rigid_fit_tolerance=PROTOCOL["wrong_ligand_rigid_fit_tolerance_angstrom"],
        interface_fraction_low=PROTOCOL["interface_count_fraction_low"],
        interface_fraction_high=PROTOCOL["interface_count_fraction_high"],
        minimum_interface_residues=PROTOCOL["minimum_interface_residues_each_partner"],
    )

    target = _aligned(target_model)
    binder = _aligned(reference_model)
    if len(target.sequence) != len(target_ca) or len(binder.sequence) != len(reference_ca):
        raise ValueError("CA/residue mapping mismatch")
    wrong_target, fit_rmsd, rotation, translation = canonicalize_wrong_target(
        target, candidate_heavy[chosen.model_index_1based], reference_heavy)
    if fit_rmsd > PROTOCOL["wrong_ligand_rigid_fit_tolerance_angstrom"]:
        raise ValueError("canonicalization exceeded frozen rigid-fit tolerance")
    binder_mask = _design_mask(target, binder)

    source_hashes = (sha256_bytes(receptor_bytes), sha256_bytes(decoy_bytes))
    pair = PinderPair(
        f"dockground_set2:{pdb_id}", pdb_id, "pilot", f"dockground_set2:{pdb_id}",
        target, binder, source_hashes,
    )
    wrong_pair = replace(pair, target=wrong_target)
    reference_stats = interface_stats(target_ca, reference_ca, 8.0)
    manifest = {
        "queue_rank": int(queue_row["queue_rank"]),
        "bound_pdb": pdb_id,
        "selection_sha256": queue_row["selection_sha256"],
        "nested_tar_sha256": sha256_file(nested_tar),
        "receptor_pdb_sha256": source_hashes[0],
        "decoy_pdb_sha256": source_hashes[1],
        "target_length": len(target.sequence),
        "binder_length": len(binder.sequence),
        "design_positions_zero_based": binder_mask.nonzero().flatten().tolist(),
        "reference_ca_interface": {
            "target_residues": reference_stats[0], "binder_residues": reference_stats[1],
            "contact_pairs": reference_stats[2],
        },
        "wrong_pose": {
            "model_index_1based": chosen.model_index_1based,
            "rigid_fit_rmsd": chosen.rigid_fit_rmsd,
            "ligand_ca_rmsd": chosen.ligand_ca_rmsd,
            "minimum_heavy_distance": chosen.minimum_heavy_distance,
            "target_interface_residues": chosen.target_interface_residues,
            "binder_interface_residues": chosen.binder_interface_residues,
            "ca_contact_pairs": chosen.ca_contact_pairs,
            "normalized_interface_mismatch": chosen.normalized_interface_mismatch,
            "canonical_target_rotation": rotation.tolist(),
            "canonical_target_translation": translation.tolist(),
        },
    }
    return Prepared(pair, wrong_pair, binder_mask, manifest)


def _write_json(path: Path, value) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def _write_jsonl(path: Path, rows) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        for row in rows:
            handle.write(canonical_json(row) + "\n")


def _assert_matches_frozen(prepared, frozen_path: Path) -> str:
    raw = frozen_path.read_bytes()
    frozen = json.loads(raw)
    records = frozen.get("records")
    if not isinstance(records, list) or len(records) != len(prepared):
        raise ValueError("frozen manifest record count does not match curated cohort")
    for item, expected in zip(prepared, records):
        observed = item.manifest_row
        exact_fields = ("queue_rank", "bound_pdb", "selection_sha256",
                        "nested_tar_sha256", "receptor_pdb_sha256",
                        "decoy_pdb_sha256", "target_length", "binder_length",
                        "design_positions_zero_based", "reference_ca_interface")
        for field in exact_fields:
            if observed[field] != expected[field]:
                raise ValueError(f"frozen manifest mismatch for {field}: {expected['bound_pdb']}")
        if observed["wrong_pose"]["model_index_1based"] != expected["wrong_pose"]["model_index_1based"]:
            raise ValueError(f"frozen wrong-pose model mismatch: {expected['bound_pdb']}")
        for field in ("target_interface_residues", "binder_interface_residues",
                      "ca_contact_pairs"):
            if observed["wrong_pose"][field] != expected["wrong_pose"][field]:
                raise ValueError(f"frozen wrong-pose interface mismatch for {field}: {expected['bound_pdb']}")
        if "input_backbone_plausibility" in expected:
            got = observed.get("input_backbone_plausibility")
            if got is None:
                raise ValueError(f"frozen N/CA/C/O plausibility missing: {expected['bound_pdb']}")
            for field in ("minimum_ncco_distance_angstrom",
                          "gplus_minimum_ncco_distance_angstrom",
                          "gminus_minimum_ncco_distance_angstrom"):
                if abs(float(got[field]) - float(expected["input_backbone_plausibility"][field])) > 1e-5:
                    raise ValueError(f"frozen N/CA/C/O plausibility mismatch for {field}: {expected['bound_pdb']}")
    return sha256_bytes(raw)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--queue", type=Path, required=True)
    parser.add_argument("--nested-tar-dir", type=Path, required=True,
                        help="Directory containing <pdb>.tar.gz selected from the outer archive")
    parser.add_argument("--proteinmpnn-source", type=Path)
    parser.add_argument("--proteinmpnn-checkpoint", type=Path)
    parser.add_argument("--proteinmpnn-kind", choices=("ca", "full"), default="ca")
    parser.add_argument("--minimum-ncco-distance", type=float,
                        help="Score-blind symmetric N/CA/C/O G+/G- minimum distance gate")
    parser.add_argument("--curate-only", action="store_true",
                        help="Write/freeze cohort artifacts and exit before model construction")
    parser.add_argument("--out-root", type=Path, required=True)
    parser.add_argument("--max-successful", type=int, default=8)
    parser.add_argument("--archive-sha256", required=True)
    parser.add_argument("--source-html-sha256", required=True)
    parser.add_argument("--git-sha", required=True)
    parser.add_argument("--frozen-manifest", type=Path)
    args = parser.parse_args()
    if args.max_successful <= 0:
        raise ValueError("max_successful must be positive")
    if args.minimum_ncco_distance is not None:
        if args.proteinmpnn_kind != "full":
            raise ValueError("N/CA/C/O plausibility gate is only defined for full ProteinMPNN")
        if args.minimum_ncco_distance <= 0:
            raise ValueError("minimum_ncco_distance must be positive")
    if not args.curate_only and (args.proteinmpnn_source is None or args.proteinmpnn_checkpoint is None):
        raise ValueError("ProteinMPNN source and checkpoint are required for scoring")

    queue_bytes = args.queue.read_bytes()
    queue = json.loads(queue_bytes)
    if not isinstance(queue, list) or not queue:
        raise ValueError("nonempty pilot queue required")

    # Phase 1: score-blind physical curation. Do not instantiate ProteinMPNN here.
    prepared = []
    exclusions = []
    for row in queue:
        pdb_id = row["bound_pdb"].lower()
        nested = args.nested_tar_dir / f"{pdb_id}.tar.gz"
        try:
            if not nested.exists():
                raise FileNotFoundError("selected nested tar is absent from archive extraction")
            item = prepare_complex(nested, row)
            if args.minimum_ncco_distance is not None:
                gplus_min, gminus_min = _ncco_pair_minima(item.pair, item.wrong_pair)
                threshold = float(args.minimum_ncco_distance)
                if gplus_min < threshold or gminus_min < threshold:
                    raise ValueError(
                        f"symmetric N/CA/C/O plausibility failed: G+={gplus_min:.6f}, "
                        f"G-={gminus_min:.6f}, threshold={threshold:.6f}")
                item.manifest_row["input_backbone_plausibility"] = {
                    "minimum_ncco_distance_angstrom": threshold,
                    "gplus_minimum_ncco_distance_angstrom": gplus_min,
                    "gminus_minimum_ncco_distance_angstrom": gminus_min,
                }
            prepared.append(item)
            if len(prepared) >= args.max_successful:
                break
        except Exception as exc:
            exclusions.append({
                "queue_rank": int(row["queue_rank"]), "bound_pdb": pdb_id,
                "reason": f"{type(exc).__name__}: {exc}",
            })
    if not prepared:
        raise RuntimeError("no score-blind Dockground complexes passed physical curation")

    frozen_manifest_sha = None
    if args.frozen_manifest is not None:
        frozen_manifest_sha = _assert_matches_frozen(prepared, args.frozen_manifest)

    effective_protocol = dict(PROTOCOL)
    effective_protocol["proteinmpnn_kind"] = args.proteinmpnn_kind
    if args.minimum_ncco_distance is not None:
        effective_protocol["symmetric_ncco_minimum_interchain_distance_angstrom"] = float(args.minimum_ncco_distance)
        effective_protocol["cohort_extension_rule"] = (
            "first hash-ranked queue entries passing original Dockground gates and the symmetric "
            "N/CA/C/O G+/G- minimum-distance gate; no model probabilities used"
        )
    config_sha = sha256_bytes(canonical_json(effective_protocol).encode())
    data_header = {
        "schema_version": 1,
        "status": "pilot paired-pose manifest frozen before ProteinMPNN scoring",
        "git_sha": args.git_sha,
        "archive_sha256": args.archive_sha256,
        "source_html_sha256": args.source_html_sha256,
        "queue_sha256": sha256_bytes(queue_bytes),
        "protocol_sha256": config_sha,
        "protocol": effective_protocol,
        "requested_max_successful": args.max_successful,
        "successful_count": len(prepared),
    }
    _write_json(args.out_root / "02_data" / "paired_pose_manifest.json",
                {**data_header, "records": [p.manifest_row for p in prepared]})
    _write_json(args.out_root / "02_data" / "exclusions.json",
                {**data_header, "exclusions": exclusions})
    _write_json(args.out_root / "02_data" / "family_clusters.json", {
        "status": "provisional pilot grouping; one Dockground complex per group",
        "source_benchmark_note": (
            "Dockground X-ray unbound benchmark construction reports <30% sequence "
            "identity between complexes; this script does not independently recluster"
        ),
        "clusters": [{"example_id": p.pair.example_id, "cluster_id": p.pair.cluster_id}
                     for p in prepared],
    })

    if args.curate_only:
        print(canonical_json({
            "status": "CURATION_ONLY_NO_MODEL_CONSTRUCTED",
            "successful_count": len(prepared),
            "exclusion_count_before_stop": len(exclusions),
            "examples": [p.pair.example_id for p in prepared],
            "protocol_sha256": config_sha,
        }))
        return

    # Phase 2: matched inverse-folding scoring after the data manifest is frozen.
    torch.set_num_threads(1)
    runner_class = (ProteinMPNNConditional if args.proteinmpnn_kind == "ca"
                    else ProteinMPNNBackboneConditional)
    runner = runner_class(
        args.proteinmpnn_source, args.proteinmpnn_checkpoint, device="cpu")
    output_prefix = "proteinmpnn" if args.proteinmpnn_kind == "ca" else "proteinmpnn_full"
    condition_rows = {"binder_only": [], "native_pose": [], "wrong_pose": []}
    residue_rows = []
    analysis_rows = []
    for item in prepared:
        out = score_target_pose_intervention(
            runner, item.pair, item.wrong_pair, item.binder_mask)
        positions = out.positions.cpu().tolist()
        native_aas = [item.pair.binder.sequence[i] for i in positions]
        condition_rows["binder_only"].append({
            "example_id": item.pair.example_id, "family": item.pair.cluster_id,
            "positions": positions, "native_aa": native_aas,
            "log_p_native": out.log_p_base_native.cpu().tolist(),
        })
        condition_rows["native_pose"].append({
            "example_id": item.pair.example_id, "family": item.pair.cluster_id,
            "positions": positions, "native_aa": native_aas,
            "log_p_native": out.log_p_native_pose_native.cpu().tolist(),
        })
        condition_rows["wrong_pose"].append({
            "example_id": item.pair.example_id, "family": item.pair.cluster_id,
            "positions": positions, "native_aa": native_aas,
            "log_p_native": out.log_p_wrong_pose_native.cpu().tolist(),
        })
        for k, position in enumerate(positions):
            residue_rows.append({
                "example_id": item.pair.example_id,
                "family": item.pair.cluster_id,
                "position_zero_based": position,
                "native_aa": native_aas[k],
                "log_p_base": float(out.log_p_base_native[k]),
                "log_p_native_pose": float(out.log_p_native_pose_native[k]),
                "log_p_wrong_pose": float(out.log_p_wrong_pose_native[k]),
                "delta_plus": float(out.delta_plus[k]),
                "delta_minus": float(out.delta_minus[k]),
                "delta_pose": float(out.delta_pose[k]),
            })
        analysis_rows.append({
            "example_id": item.pair.example_id,
            "family": item.pair.cluster_id,
            "n_design_positions": len(positions),
            "mean_log_p_base": float(out.log_p_base_native.mean()),
            "mean_log_p_native_pose": float(out.log_p_native_pose_native.mean()),
            "mean_log_p_wrong_pose": float(out.log_p_wrong_pose_native.mean()),
            "mean_delta_plus": float(out.delta_plus.mean()),
            "mean_delta_minus": float(out.delta_minus.mean()),
            "mean_delta_pose": float(out.delta_pose.mean()),
            "fraction_delta_pose_positive": float((out.delta_pose > 0).float().mean()),
        })

    baseline_dir = args.out_root / "03_baselines"
    _write_jsonl(baseline_dir / f"{output_prefix}_binder_only.jsonl", condition_rows["binder_only"])
    _write_jsonl(baseline_dir / f"{output_prefix}_native_pose.jsonl", condition_rows["native_pose"])
    _write_jsonl(baseline_dir / f"{output_prefix}_wrong_pose.jsonl", condition_rows["wrong_pose"])
    _write_json(baseline_dir / f"{output_prefix}_provenance.json", {
        "git_sha": args.git_sha,
        "protocol_sha256": config_sha,
        "data_manifest_sha256": (frozen_manifest_sha or
                                 sha256_file(args.out_root / "02_data" / "paired_pose_manifest.json")),
        "frozen_manifest_path": str(args.frozen_manifest) if args.frozen_manifest else None,
        "proteinmpnn": runner.provenance,
        "seed": None,
        "determinism_note": "conditional scoring uses fixed decoding order and no sampling",
    })
    _write_jsonl(args.out_root / "05_pilot" / "residue_level_results.jsonl", residue_rows)

    analysis_path = args.out_root / "06_analysis" / "intervention_analysis.csv"
    analysis_path.parent.mkdir(parents=True, exist_ok=True)
    with analysis_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(analysis_rows[0]))
        writer.writeheader()
        writer.writerows(analysis_rows)
    print(canonical_json({
        "successful_count": len(prepared),
        "exclusion_count_before_stop": len(exclusions),
        "mean_example_delta_pose": sum(r["mean_delta_pose"] for r in analysis_rows) / len(analysis_rows),
        "examples": [r["example_id"] for r in analysis_rows],
    }))


if __name__ == "__main__":
    main()
