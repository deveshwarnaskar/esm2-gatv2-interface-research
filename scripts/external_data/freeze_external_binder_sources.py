"""Freeze score-blind external source candidate pools for the independent baseline engine.

No model outputs are read. Inputs are source snapshots downloaded separately and
identified by SHA256 in the output manifest.
"""
from __future__ import annotations

import argparse
import hashlib
import html
import json
from pathlib import Path
import re

AA20 = set("ACDEFGHIKLMNPQRSTVWY")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def canonical_sequence(value: object) -> str | None:
    if not isinstance(value, str):
        return None
    seq = value.strip().upper()
    return seq if seq and set(seq) <= AA20 else None


def parse_capri(path: Path) -> tuple[list[dict], list[dict], dict]:
    text = path.read_text(errors="replace")
    blocks = re.split(r"<tr class='targetline'>", text)[1:]
    accepted: list[dict] = []
    rejected: list[dict] = []
    seen_pdb: set[str] = set()
    parsed = 0
    for block in blocks:
        m = re.search(r"href='index\.php\?(T\d+)'>(T\d+)</a>", block)
        if not m:
            continue
        parsed += 1
        target_id = m.group(1)
        pm = re.search(r'pdbe/entry/pdb/([^\"]+)\"[^>]*>([^<]+)</a>', block)
        pdb_id = pm.group(2).strip().lower() if pm else None
        dm = re.search(r'<td class=\'description\' colspan="2">(.*?)</td>', block, re.S)
        description = html.unescape(re.sub(r"<[^>]+>", "", dm.group(1)).strip()) if dm else None
        sm = re.search(r"<td class='stoichiometry'>.*?>([^<>]+)</span>", block, re.S)
        stoich = sm.group(1).strip() if sm else None
        nm = re.search(r"<td class='interfaces'>(\d+)</td>", block)
        interfaces = int(nm.group(1)) if nm else None
        im = re.search(r"Number of decoys:\s*(\d+).*?reduced_width.*?>([^<]+)</span>", block, re.S)
        decoys = int(im.group(1)) if im else None
        chain_info = im.group(2).strip() if im else None
        cm = re.fullmatch(r"([^ :]+):([^ :]+)\s+(\d+):(\d+)", chain_info or "")
        reason = None
        if not pdb_id or not cm:
            reason = "missing_or_unparsed_pdb_or_chain_mapping"
        elif stoich != "AB" or interfaces != 1:
            reason = "not_single_interface_AB"
        elif int(cm.group(3)) < 40 or int(cm.group(4)) < 40:
            reason = "chain_shorter_than_40_residues"
        elif pdb_id in seen_pdb:
            reason = "duplicate_native_pdb_keep_lowest_target_id"
        if reason:
            rejected.append({"source_id": target_id, "pdb_id": pdb_id, "reason": reason})
            continue
        seen_pdb.add(pdb_id)
        accepted.append({
            "source": "CAPRI_Scoreset_v2022",
            "source_id": target_id,
            "pdb_id": pdb_id,
            "description": description,
            "stoichiometry": stoich,
            "interface_count": interfaces,
            "decoy_count_first_interface": decoys,
            "target_chain": cm.group(1),
            "binder_chain": cm.group(2),
            "target_length_reported": int(cm.group(3)),
            "binder_length_reported": int(cm.group(4)),
            "native_url": f"https://scoreset.org/targets/{target_id}.1.pdb",
            "predicted_decoy_url": f"https://scoreset.org/database/P-{target_id}.1.pdb.gz",
            "scorer_decoy_url": f"https://scoreset.org/database/S-{target_id}.1.pdb.gz",
            "unbound_decoy_url": f"https://scoreset.org/database/U-{target_id}.1.pdb.gz",
        })
    accepted.sort(key=lambda r: int(r["source_id"][1:]))
    accepted = accepted[:32]
    return accepted, rejected, {"parsed_targets": parsed, "accepted_pool": len(accepted), "rejected_records": len(rejected)}


def parse_sabdab(path: Path) -> tuple[list[dict], list[dict], dict]:
    data = json.loads(path.read_text())
    results = list(data.get("results", []))[:64]
    antigens = {x.get("id"): x for x in data.get("antigen_instances", [])}
    accepted: list[dict] = []
    rejected: list[dict] = []
    seen_keys: set[tuple[str, str, str]] = set()
    for row in results:
        rid = str(row.get("id", "UNKNOWN"))
        reasons: list[str] = []
        pdb_entry = row.get("pdb_entry") or {}
        pdb_raw = str(pdb_entry.get("id", ""))
        pdb_id = pdb_raw.removeprefix("pdb_").lstrip("0") or None
        heavy = row.get("heavy_like_segment") or {}
        binder_seq = canonical_sequence(heavy.get("sequence"))
        binder_chain = heavy.get("sabdab_auth_asym_id")
        bindings = list(row.get("antigen_bindings") or [])
        antigen = antigens.get(bindings[0].get("antigen_instance_id")) if len(bindings) == 1 else None
        poly = (antigen or {}).get("polymer_instance") or {}
        target_seq = canonical_sequence(poly.get("sequence"))
        target_chain = poly.get("sabdab_auth_asym_id")
        if row.get("type") != "SD-H" or row.get("light_like_segment") is not None:
            reasons.append("not_single_domain_heavy_only")
        if len(bindings) != 1:
            reasons.append("requires_exactly_one_antigen_binding")
        if not antigen or poly.get("entity_type") != "PROTEIN":
            reasons.append("antigen_not_single_resolved_protein_instance")
        if not binder_seq or not target_seq:
            reasons.append("noncanonical_or_missing_sequence")
        if binder_seq and len(binder_seq) < 40:
            reasons.append("binder_shorter_than_40_residues")
        if target_seq and len(target_seq) < 40:
            reasons.append("target_shorter_than_40_residues")
        if not pdb_id or not binder_chain or not target_chain:
            reasons.append("missing_pdb_or_chain_mapping")
        key = (pdb_id or "", str(binder_chain or ""), str(target_chain or ""))
        if key in seen_keys:
            reasons.append("duplicate_pdb_chain_pair_in_window")
        if reasons:
            rejected.append({"source_id": rid, "pdb_id": pdb_id, "reasons": reasons})
            continue
        seen_keys.add(key)
        accepted.append({
            "source": "SAbDab2_live_snapshot",
            "source_id": rid,
            "sabdab2_id": row.get("antibody_id"),
            "pdb_id": pdb_id.lower(),
            "binder_chain": binder_chain,
            "target_chain": target_chain,
            "binder_sequence": binder_seq,
            "target_sequence": target_seq,
            "target_name": poly.get("name"),
            "release_date": pdb_entry.get("release_date"),
            "structure_method": pdb_entry.get("structure_method"),
            "resolution": pdb_entry.get("resolution"),
            "all_cdr_coords_resolved": bool(row.get("all_cdr_coords_resolved")),
            "binding_distance_angstrom": bindings[0].get("distance"),
            "source_api_instance_url": f"https://sabdab.opig.stats.ox.ac.uk/api/antibody-instance/{rid}",
            "source_entry_url": f"https://sabdab.opig.stats.ox.ac.uk/pdb/{pdb_id}/",
        })
    return accepted, rejected, {
        "api_total_matching_query": data.get("total"),
        "api_page_limit": data.get("limit"),
        "api_page_offset": data.get("offset"),
        "bounded_window_examined": len(results),
        "accepted_pool": len(accepted),
        "rejected_records": len(rejected),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--capri-html", type=Path, required=True)
    ap.add_argument("--sabdab-json", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    capri, capri_rej, capri_counts = parse_capri(args.capri_html)
    sabdab, sabdab_rej, sabdab_counts = parse_sabdab(args.sabdab_json)
    manifest = {
        "schema_version": 1,
        "date": "2026-10-06",
        "score_blind": True,
        "model_outputs_read": False,
        "novelty_claim": "NONE",
        "selection_rules_frozen_before_family_or_pose_scoring": True,
        "capri": {
            "source_name": "CAPRI Scoreset v2022",
            "official_url": "https://scoreset.org/index.php?browse",
            "source_snapshot_sha256": sha256_file(args.capri_html),
            "rule": "From all official browse targets: stoichiometry AB, exactly one interface, both reported chains >=40 residues, keep lowest target ID for duplicate native PDB; sort target ID; freeze first 32 unique native PDBs.",
            "counts": capri_counts,
            "candidates": capri,
            "source_rejections": capri_rej,
        },
        "sabdab2": {
            "source_name": "SAbDab2",
            "official_url": "https://sabdab.opig.stats.ox.ac.uk/",
            "query_url": "https://sabdab.opig.stats.ox.ac.uk/api/frontend/antibody-instance-search?antibody_type=SD-H&antigen_type=PROTEIN&released_after=2024-01-01&limit=500&offset=0&order_by=id",
            "query_snapshot_sha256": sha256_file(args.sabdab_json),
            "versioned_reference": {"zenodo_record": 22019991, "version": "0.2.0", "publication_date": "2026-08-20", "license": "CC-BY-4.0"},
            "rule": "Examine exactly the first 64 API results in order_by=id from the frozen query snapshot; require SD-H with no light chain, exactly one protein antigen binding, canonical target/binder sequences >=40 residues, unambiguous PDB and chain mapping, and unique PDB/binder/target chain triple.",
            "counts": sabdab_counts,
            "candidates": sabdab,
            "source_rejections": sabdab_rej,
        },
        "guardrails": [
            "Source selection uses only source metadata and sequences; no model probability, loss, generated sequence, or architecture output is read.",
            "Every candidate remains uncleared until both target and binder chains pass project-wide family/domain exclusion.",
            "Native coordinate completeness and wrong-pose physical plausibility/contact retention are later gates.",
            "Historical validation and final holdout are exclusion anchors only and are never scored for selection.",
        ],
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"capri": capri_counts, "sabdab2": sabdab_counts}, sort_keys=True))


if __name__ == "__main__":
    main()
