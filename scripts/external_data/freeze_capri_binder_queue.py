"""Freeze the 2026-10-06 CAPRI binder/assembly source queue before model scoring.

Inputs are the official CAPRI Scoreset v2022 JSON and Targets/Info archives.
No model outputs are read. All 10 source-label candidates are retained in the
ledger even when source semantics or coordinate mapping make them unsuitable.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

from Bio.PDB import PDBParser
from Bio.Data.IUPACData import protein_letters_3to1

AA3 = {k.upper(): v for k, v in protein_letters_3to1.items()}
AA3.update({"MSE": "M"})
QUERY_TYPES = {"antigen/antibody", "nanobody binding", "artificial binding"}
EXPECTED_SOURCE_SHA = "8181735d759aedd687282015173479a0b7c225090845bc98905239915e58602e"
EXPECTED_SOURCE_BYTES = 119938
EXPECTED_IDS = ["T042", "T050", "T053", "T054", "T088", "T096", "T097", "T123", "T124", "T165"]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def chains_from_pdb(path: Path) -> dict[str, dict]:
    structure = PDBParser(QUIET=True).get_structure(path.stem, path)
    model = next(structure.get_models())
    result = {}
    for chain in model:
        seq = []
        complete = 0
        for residue in chain:
            aa = AA3.get(residue.resname.upper())
            if not aa:
                continue
            seq.append(aa)
            atom_ok = all(name in residue for name in ("N", "CA", "C", "O"))
            complete += int(atom_ok)
        if seq:
            result[str(chain.id)] = {
                "sequence": "".join(seq),
                "residue_count": len(seq),
                "n_ca_c_o_complete_count": complete,
                "all_n_ca_c_o_complete": complete == len(seq),
            }
    return result


def normalize_targets(data: object) -> list[dict]:
    if isinstance(data, dict) and "targets" in data:
        data = data["targets"]
    if isinstance(data, dict) and "target" in data:
        data = data["target"]
    if isinstance(data, dict):
        return [data]
    if isinstance(data, list):
        return data
    raise TypeError(type(data))


def interface_dict(target: dict) -> dict:
    interface = target.get("interface")
    if isinstance(interface, list):
        if len(interface) != 1:
            raise ValueError(f"expected one interface for {target.get('@id')}")
        interface = interface[0]
    if not isinstance(interface, dict):
        raise ValueError(f"missing interface for {target.get('@id')}")
    return interface


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--source-json", type=Path, required=True)
    ap.add_argument("--targets-dir", type=Path, required=True)
    ap.add_argument("--info-archive", type=Path, required=True)
    ap.add_argument("--targets-archive", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    if args.source_json.stat().st_size != EXPECTED_SOURCE_BYTES:
        raise ValueError("official scoreset.json byte count changed")
    if sha256_file(args.source_json) != EXPECTED_SOURCE_SHA:
        raise ValueError("official scoreset.json SHA256 changed")

    source = json.loads(args.source_json.read_text())
    targets = normalize_targets(source)
    selected = [t for t in targets if str(t.get("interaction_type", "")) in QUERY_TYPES]
    selected.sort(key=lambda x: int(str(x["@id"])[1:]))
    ids = [str(t["@id"]) for t in selected]
    if ids != EXPECTED_IDS:
        raise ValueError(f"CAPRI source-label candidate IDs changed: {ids}")

    records = []
    parser = PDBParser(QUIET=True)
    del parser  # force all parsing through chains_from_pdb for deterministic fields
    for target in selected:
        tid = str(target["@id"])
        interface = interface_dict(target)
        chain_spec = str(interface.get("@chains", ""))
        if ":" not in chain_spec:
            receptor_chains, ligand_chains = [], []
        else:
            left, right = chain_spec.split(":", 1)
            receptor_chains = list(left.strip())
            ligand_chains = list(right.strip())
        pdb_path = args.targets_dir / f"{tid}.1.pdb"
        json_path = args.targets_dir / f"{tid}.1.json"
        if not pdb_path.exists() or not json_path.exists():
            raise FileNotFoundError(tid)
        chain_data = chains_from_pdb(pdb_path)
        missing = [c for c in receptor_chains + ligand_chains if c not in chain_data]
        mapping_status = "PASS_SOURCE_CHAIN_MAPPING" if not missing and receptor_chains and ligand_chains else "FAIL_SOURCE_CHAIN_MAPPING"
        semantic_status = "GENERIC_OR_ASSEMBLY_ONLY"
        baseline_compatibility = "CONDITIONAL"
        notes = []
        if tid in {"T050", "T096", "T097", "T123"}:
            semantic_status = "BINDER_SPECIFIC_SOURCE_DESCRIPTION"
        elif tid == "T165":
            semantic_status = "BINDER_SPECIFIC_SOURCE_DESCRIPTION"
            baseline_compatibility = "MULTICHAIN_BINDER_NOT_PRIMARY_SINGLE_BINDER_QUEUE"
        elif tid == "T124":
            semantic_status = "SOURCE_BINDER_LABEL_COORDINATE_MAPPING_UNRESOLVED"
            baseline_compatibility = "BLOCKED_SOURCE_MAPPING"
            notes.append("Source metadata labels ligand as antibody but target-file chain B is PorM-like and metadata ligand range duplicates receptor-domain range; do not treat as nanobody until independently resolved.")
        elif tid in {"T042", "T088"}:
            semantic_status = "DESIGNED_OR_SYNTHETIC_SELF_ASSEMBLY_NOT_BINDER_SPECIFIC"
        elif tid in {"T053", "T054"}:
            semantic_status = "ARTIFICIAL_BINDING_AMBIGUOUS_BINDER_SEMANTICS"
        if mapping_status != "PASS_SOURCE_CHAIN_MAPPING":
            baseline_compatibility = "BLOCKED_SOURCE_MAPPING"
        components = interface.get("component")
        if isinstance(components, dict):
            components = [components]
        record = {
            "target_id": tid,
            "native_pdb": str(target.get("@pdb", "")).lower(),
            "pmid": str(target.get("@pmid", "")),
            "description": target.get("description"),
            "interaction_type": target.get("interaction_type"),
            "docking_type": target.get("docking_type"),
            "stoichiometry": target.get("@stoichiometry"),
            "reported_decoys": int(interface.get("number_of_decoys", 0)),
            "interface_chains": chain_spec,
            "reported_interface_lengths": interface.get("@lengths"),
            "receptor_chains": receptor_chains,
            "ligand_chains": ligand_chains,
            "source_components": components or [],
            "chain_mapping_status": mapping_status,
            "missing_target_file_chains": missing,
            "semantic_status": semantic_status,
            "baseline_compatibility": baseline_compatibility,
            "notes": notes,
            "target_pdb_sha256": sha256_file(pdb_path),
            "target_json_sha256": sha256_file(json_path),
            "chains": chain_data,
            "source_target_page": f"https://scoreset.org/index.php?{tid}",
            "source_target_pdb": f"https://scoreset.org/targets/{tid}.1.pdb",
            "source_target_json": f"https://scoreset.org/targets/{tid}.1.json",
        }
        records.append(record)

    out = {
        "schema_version": 1,
        "status": "SOURCE_AND_CHAIN_MAPPING_FROZEN_NO_MODEL_SCORING",
        "date": "2026-10-06",
        "score_blind": True,
        "model_outputs_read": False,
        "novelty_claims": "NONE",
        "source": {
            "name": "CAPRI Scoreset v2022",
            "scoreset_json_url": "https://scoreset.org/scoreset.json",
            "scoreset_json_bytes": args.source_json.stat().st_size,
            "scoreset_json_sha256": sha256_file(args.source_json),
            "info_archive_url": "https://scoreset.org/archive/Scoreset_v2022_Info.tar.bz2",
            "info_archive_sha256": sha256_file(args.info_archive),
            "targets_archive_url": "https://scoreset.org/archive/Scoreset_v2022_Targets.tar.bz2",
            "targets_archive_sha256": sha256_file(args.targets_archive),
            "query_rule": "interaction_type in {antigen/antibody, nanobody binding, artificial binding}; no source-label exclusion before coordinate review",
            "source_total_targets": len(targets),
            "candidate_count": len(records),
            "reported_decoys_total": sum(r["reported_decoys"] for r in records),
        },
        "records": records,
        "guardrails": [
            "Source labels do not establish family independence, physical wrong-pose suitability, affinity, or binding improvement.",
            "Receptor/ligand is only a CAPRI interface convention; biological target/binder semantics are recorded separately.",
            "Both target and binder chains require project-wide family/domain screening before baseline use.",
            "No decoy is selected and no model output is read at this checkpoint.",
        ],
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "candidate_count": len(records),
        "reported_decoys_total": out["source"]["reported_decoys_total"],
        "binder_specific_source_descriptions": sum(r["semantic_status"] == "BINDER_SPECIFIC_SOURCE_DESCRIPTION" for r in records),
        "blocked_source_mapping": sum(r["baseline_compatibility"] == "BLOCKED_SOURCE_MAPPING" for r in records),
        "all_interface_chains_n_ca_c_o_complete": sum(all(c["all_n_ca_c_o_complete"] for c in r["chains"].values()) for r in records),
    }, sort_keys=True))


if __name__ == "__main__":
    main()
