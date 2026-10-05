"""Score-blind family/domain screen for physically qualified Dockground candidates.

The screen applies the already-predeclared future-cohort sequence relation,
uses historical/scored data only as exclusion anchors, and never reads model
probabilities. It produces clean transitive complex-family components but does
not choose a train/development split.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import gc
import gzip
import hashlib
import json
from pathlib import Path
import re
import runpy

from Bio.Align import PairwiseAligner, substitution_matrices

from interface_esm.data.curation import (
    domain_aware_homology_stats,
    sequence_components_domain_aware,
)

AA20 = set("ACDEFGHIKLMNPQRSTVWY")
PDB_RE = re.compile(r"(?i)([0-9][a-z0-9]{3})")


def canonical_json(value) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def load_gzip_json(path: Path) -> dict:
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        return json.load(handle)


def verify_historical_catalog(path: Path, expected_sha: str) -> dict:
    data = load_gzip_json(path)
    if data.get("sha256") != expected_sha:
        raise ValueError("historical catalog internal SHA256 changed")
    payload = {k: v for k, v in data.items() if k != "sha256"}
    if sha256_bytes(canonical_json(payload).encode()) != expected_sha:
        raise ValueError("historical catalog canonical payload SHA256 changed")
    return data


def verify_manifest(path: Path, expected_sha: str) -> dict:
    data = load_gzip_json(path)
    if data.get("sha256") != expected_sha:
        raise ValueError(f"manifest internal SHA256 changed: {path}")
    payload = data.get("payload")
    if not isinstance(payload, dict):
        raise ValueError("manifest payload missing")
    if sha256_bytes(canonical_json(payload).encode()) != expected_sha:
        raise ValueError(f"manifest canonical payload SHA256 changed: {path}")
    return data


def require_sequence(sequence: str, label: str) -> str:
    if not sequence or not set(sequence) <= AA20:
        raise ValueError(f"noncanonical or empty sequence in {label}")
    return sequence


def pdb_ids_from_record(record: dict) -> set[str]:
    ids = set()
    direct = record.get("pdb_id")
    if isinstance(direct, str) and PDB_RE.fullmatch(direct.strip()):
        ids.add(direct.lower())
    official = record.get("official_row") or {}
    if isinstance(official, dict):
        for key, value in official.items():
            if "pdb" not in key.lower() or not isinstance(value, str):
                continue
            ids.update(match.lower() for match in PDB_RE.findall(value))
    return ids


def queue_pdb_ids(row: dict) -> set[str]:
    result = set()
    for key in ("bound_pdb", "unbound1_pdb", "unbound2_pdb"):
        value = str(row.get(key, "")).strip().lower()
        if PDB_RE.fullmatch(value):
            result.add(value)
    return result


def stable_family_id(members: list[dict]) -> str:
    ids = sorted(member["pdb_id"] for member in members)
    return hashlib.sha256(canonical_json(ids).encode()).hexdigest()[:20]


class DisjointSet:
    def __init__(self, n: int):
        self.parent = list(range(n))

    def find(self, i: int) -> int:
        while self.parent[i] != i:
            self.parent[i] = self.parent[self.parent[i]]
            i = self.parent[i]
        return i

    def union(self, a: int, b: int) -> None:
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.parent[ra] = rb


def partition_complex_components(rows: list[dict]) -> tuple[list[dict], list[dict]]:
    """Build transitive components and remove a whole component on any anchor hit."""
    dsu = DisjointSet(len(rows))
    seen_component: dict[str, int] = {}
    for i, row in enumerate(rows):
        for component in (row["target_sequence_component"], row["binder_sequence_component"]):
            if component in seen_component:
                dsu.union(i, seen_component[component])
            else:
                seen_component[component] = i

    groups: dict[int, list[dict]] = defaultdict(list)
    for i, row in enumerate(rows):
        groups[dsu.find(i)].append(row)

    clean_components = []
    excluded_components = []
    for members in groups.values():
        members = sorted(members, key=lambda r: r["queue_rank"])
        family = {
            "family_id": stable_family_id(members),
            "minimum_queue_rank": min(r["queue_rank"] for r in members),
            "members": members,
        }
        if any(r["anchor_overlap"] for r in members):
            excluded_components.append(family)
        else:
            clean_components.append(family)
    clean_components.sort(key=lambda f: f["minimum_queue_rank"])
    excluded_components.sort(key=lambda f: f["minimum_queue_rank"])
    return clean_components, excluded_components


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--physical-summary", type=Path, required=True)
    parser.add_argument("--physical-records", type=Path, required=True)
    parser.add_argument("--expected-physical-summary-sha256", required=True)
    parser.add_argument("--expected-physical-records-sha256", required=True)
    parser.add_argument("--queue", type=Path, required=True)
    parser.add_argument("--nested-tar-dir", type=Path, required=True)
    parser.add_argument("--exposed-pdbs", type=Path, required=True)
    parser.add_argument("--historical-catalog", type=Path, required=True)
    parser.add_argument("--expected-historical-sha256", required=True)
    parser.add_argument("--post-release-manifest", type=Path, required=True)
    parser.add_argument("--expected-post-release-sha256", required=True)
    parser.add_argument("--future-manifest", type=Path, required=True)
    parser.add_argument("--expected-future-sha256", required=True)
    parser.add_argument("--curation-script", type=Path,
                        default=Path("scripts/run_dockground_proteinmpnn_pilot.py"))
    parser.add_argument("--minimum-clean-families", type=int, default=24)
    parser.add_argument("--git-sha", required=True)
    parser.add_argument("--out-root", type=Path, required=True)
    args = parser.parse_args()
    if args.minimum_clean_families <= 0:
        parser.error("minimum-clean-families must be positive")

    if sha256_file(args.physical_summary) != args.expected_physical_summary_sha256:
        raise ValueError("physical summary bytes changed")
    if sha256_file(args.physical_records) != args.expected_physical_records_sha256:
        raise ValueError("physical record bytes changed")
    physical_summary = json.loads(args.physical_summary.read_text())
    physical_rows = [json.loads(line) for line in args.physical_records.read_text().splitlines() if line]
    pass_rows = [r for r in physical_rows if r["status"] == "PASS_ALL_SCORE_BLIND_PHYSICAL_GATES"]
    if len(pass_rows) != physical_summary["pass_all_physical_gates_unexposed"]:
        raise ValueError("physical pass count disagrees with frozen summary")
    if [r["pdb_id"] for r in pass_rows] != physical_summary["unexposed_pass_pdb_ids_in_queue_order"]:
        raise ValueError("physical pass order disagrees with frozen summary")

    queue_bytes = args.queue.read_bytes()
    queue = json.loads(queue_bytes)
    if sha256_bytes(queue_bytes) != physical_summary["queue_sha256"]:
        raise ValueError("full Dockground queue changed")
    queue_by_pdb = {row["bound_pdb"].lower(): row for row in queue}
    if len(queue_by_pdb) != len(queue):
        raise ValueError("Dockground queue contains duplicate bound PDB IDs")

    exposed_bytes = args.exposed_pdbs.read_bytes()
    if sha256_bytes(exposed_bytes) != physical_summary["exposed_pdbs_sha256"]:
        raise ValueError("exposed Dockground list changed")
    exposed = [x.strip().lower() for x in exposed_bytes.decode().splitlines() if x.strip()]

    history = verify_historical_catalog(args.historical_catalog, args.expected_historical_sha256)
    post = verify_manifest(args.post_release_manifest, args.expected_post_release_sha256)
    future = verify_manifest(args.future_manifest, args.expected_future_sha256)

    curation = runpy.run_path(str(args.curation_script), run_name="dockground_family_screen_source")
    extract_nested = curation["_extract_nested_pdbs"]
    parse_models = curation["_parse_models"]
    aligned_chain = curation["_aligned"]

    def extract_sequences(pdb_id: str, expected: dict | None = None) -> dict:
        path = args.nested_tar_dir / f"{pdb_id}.tar.gz"
        if expected is not None and sha256_file(path) != expected["nested_tar_sha256"]:
            raise ValueError(f"nested Dockground tar changed: {pdb_id}")
        receptor_bytes, decoy_bytes = extract_nested(path, pdb_id)
        if expected is not None:
            if sha256_bytes(receptor_bytes) != expected["receptor_pdb_sha256"]:
                raise ValueError(f"receptor PDB changed: {pdb_id}")
            if sha256_bytes(decoy_bytes) != expected["decoy_pdb_sha256"]:
                raise ValueError(f"decoy PDB changed: {pdb_id}")
        receptor_models = parse_models(receptor_bytes, f"{pdb_id}_u1_family")
        ligand_models = parse_models(decoy_bytes, f"{pdb_id}_u2_family")
        if len(receptor_models) != 1 or len(ligand_models) != 100:
            raise ValueError(f"unexpected Dockground model count: {pdb_id}")
        target = aligned_chain(receptor_models[0])
        binder = aligned_chain(ligand_models[0])
        result = {
            "target_sequence": require_sequence(target.sequence, f"{pdb_id}:target"),
            "binder_sequence": require_sequence(binder.sequence, f"{pdb_id}:binder"),
            "nested_tar_sha256": sha256_file(path),
            "receptor_pdb_sha256": sha256_bytes(receptor_bytes),
            "decoy_pdb_sha256": sha256_bytes(decoy_bytes),
        }
        del receptor_models, ligand_models, target, binder
        gc.collect()
        return result

    candidates = []
    pass_by_pdb = {row["pdb_id"]: row for row in pass_rows}
    for row in pass_rows:
        pdb = row["pdb_id"]
        qrow = queue_by_pdb[pdb]
        seqs = extract_sequences(pdb, row)
        candidates.append({
            "pdb_id": pdb,
            "queue_rank": int(row["queue_rank"]),
            "selection_sha256": row["selection_sha256"],
            "direct_pdb_ids": sorted(queue_pdb_ids(qrow)),
            **seqs,
        })

    anchor_sequences: dict[str, set[str]] = defaultdict(set)
    anchor_pdb_ids: set[str] = set()

    def add_anchor(label: str, sequences: list[str], pdb_ids: set[str]) -> None:
        for sequence in sequences:
            sequence = require_sequence(sequence, label)
            anchor_sequences[sequence].add(label)
        anchor_pdb_ids.update(p.lower() for p in pdb_ids)

    for record in history["records"]:
        add_anchor(
            "historical:" + str(record.get("id", record.get("pdb_id", "unknown"))),
            list(record["sequences"]), pdb_ids_from_record(record))

    for source, manifest in (("post64", post), ("future18", future)):
        for record in manifest["payload"]["records"]:
            add_anchor(
                f"{source}:{record['example_id']}",
                [record["target"]["sequence"], record["binder"]["sequence"]],
                {record["pdb_id"].lower()},
            )

    exposed_inventory = []
    for pdb in exposed:
        qrow = queue_by_pdb[pdb]
        seqs = extract_sequences(pdb)
        add_anchor(f"dockground_exposed:{pdb}",
                   [seqs["target_sequence"], seqs["binder_sequence"]],
                   queue_pdb_ids(qrow))
        exposed_inventory.append({"pdb_id": pdb, **seqs})

    candidate_sequences = sorted({s for row in candidates for s in (row["target_sequence"], row["binder_sequence"])})
    sequence_component, candidate_pairwise_comparisons = sequence_components_domain_aware(candidate_sequences)

    aligner = PairwiseAligner(
        mode="local", substitution_matrix=substitution_matrices.load("BLOSUM62"),
        open_gap_score=-10, extend_gap_score=-0.5)
    anchor_hits: dict[str, list[dict]] = {}
    anchor_pair_checks = 0
    anchor_alignments_run = 0
    for sequence in candidate_sequences:
        hits = []
        for subject in sorted(anchor_sequences):
            anchor_pair_checks += 1
            if min(len(sequence), len(subject)) / max(len(sequence), len(subject)) < 0.40:
                continue
            anchor_alignments_run += 1
            stats = domain_aware_homology_stats(sequence, subject, aligner=aligner)
            if stats:
                hits.append({
                    "anchor_sequence_sha256": sha256_bytes(subject.encode()),
                    "anchor_labels": sorted(anchor_sequences[subject]),
                    **stats,
                })
        anchor_hits[sequence] = hits

    enriched = []
    within_pair = []
    for row in candidates:
        target_component = sequence_component[row["target_sequence"]]
        binder_component = sequence_component[row["binder_sequence"]]
        direct_hits = sorted(set(row["direct_pdb_ids"]) & anchor_pdb_ids)
        target_hits = anchor_hits[row["target_sequence"]]
        binder_hits = anchor_hits[row["binder_sequence"]]
        item = {
            **row,
            "target_sequence_sha256": sha256_bytes(row["target_sequence"].encode()),
            "binder_sequence_sha256": sha256_bytes(row["binder_sequence"].encode()),
            "target_sequence_component": target_component,
            "binder_sequence_component": binder_component,
            "direct_anchor_pdb_hits": direct_hits,
            "target_anchor_hits": target_hits,
            "binder_anchor_hits": binder_hits,
            "anchor_overlap": bool(direct_hits or target_hits or binder_hits),
        }
        enriched.append(item)
        if target_component == binder_component:
            within_pair.append(item)

    accepted = [row for row in enriched if row["target_sequence_component"] != row["binder_sequence_component"]]
    clean_components, excluded_components = partition_complex_components(accepted)
    component_count = len(clean_components) + len(excluded_components)

    clean_records = sum(len(f["members"]) for f in clean_components)
    decision = (
        "FAMILY_GATE_PASS_SPLIT_NOT_YET_FROZEN"
        if len(clean_components) >= args.minimum_clean_families
        else "FAMILY_GATE_FAIL_CHANGE_DATA_SOURCE"
    )

    summary = {
        "schema_version": 1,
        "status": decision,
        "git_sha": args.git_sha,
        "score_blind": True,
        "physical_summary_sha256": args.expected_physical_summary_sha256,
        "physical_records_sha256": args.expected_physical_records_sha256,
        "queue_sha256": sha256_bytes(queue_bytes),
        "historical_catalog_sha256": args.expected_historical_sha256,
        "post_release_manifest_sha256": args.expected_post_release_sha256,
        "future_manifest_sha256": args.expected_future_sha256,
        "counts": {
            "physical_candidates": len(candidates),
            "candidate_unique_sequences": len(candidate_sequences),
            "candidate_sequence_pairwise_comparisons": candidate_pairwise_comparisons,
            "anchor_records_historical": len(history["records"]),
            "anchor_records_post_release": len(post["payload"]["records"]),
            "anchor_records_future": len(future["payload"]["records"]),
            "anchor_records_dockground_exposed": len(exposed_inventory),
            "unique_anchor_sequences": len(anchor_sequences),
            "anchor_direct_pdb_ids": len(anchor_pdb_ids),
            "candidate_anchor_pair_checks": anchor_pair_checks,
            "candidate_anchor_alignments_run": anchor_alignments_run,
            "within_pair_homology_exclusions": len(within_pair),
            "candidate_complex_components_after_within_pair": component_count,
            "anchor_tainted_components": len(excluded_components),
            "anchor_tainted_records": sum(len(f["members"]) for f in excluded_components),
            "clean_components": len(clean_components),
            "clean_records": clean_records,
        },
        "minimum_clean_family_components": args.minimum_clean_families,
        "homology_parameters": {
            "matrix": "BLOSUM62",
            "gap_open": -10.0,
            "gap_extension": -0.5,
            "whole_chain_identity": 0.30,
            "whole_chain_coverage_both": 0.80,
            "embedded_domain_identity": 0.40,
            "embedded_domain_min_aligned": 40,
            "embedded_domain_shorter_coverage": 0.80,
            "embedded_domain_longer_coverage": 0.40,
            "length_ratio_prefilter": 0.40,
            "complex_linkage": "transitive through either partner sequence component",
        },
        "guardrails": [
            "No inverse-folding or successor probability was read during this screen.",
            "Original validation/final-holdout sequence/PDB metadata are exclusion anchors only; no model score or label is used.",
            "Any candidate component touching an anchor is removed in full.",
            "No train/development split is selected by this script.",
            "Sequence/domain screening cannot exclude all remote structural homology or external-model pretraining overlap.",
        ],
    }

    args.out_root.mkdir(parents=True, exist_ok=True)
    (args.out_root / "candidate_sequences.json").write_text(
        json.dumps(enriched, indent=2, sort_keys=True) + "\n")
    (args.out_root / "exposed_dockground_inventory.json").write_text(
        json.dumps(exposed_inventory, indent=2, sort_keys=True) + "\n")
    (args.out_root / "family_components.json").write_text(
        json.dumps({"clean_components": clean_components}, indent=2, sort_keys=True) + "\n")
    (args.out_root / "exclusions.json").write_text(
        json.dumps({
            "within_pair_homology": within_pair,
            "anchor_tainted_components": excluded_components,
        }, indent=2, sort_keys=True) + "\n")
    (args.out_root / "anchor_summary.json").write_text(
        json.dumps({
            "historical_catalog_sha256": args.expected_historical_sha256,
            "post_release_manifest_sha256": args.expected_post_release_sha256,
            "future_manifest_sha256": args.expected_future_sha256,
            "unique_anchor_sequences": len(anchor_sequences),
            "anchor_direct_pdb_ids": len(anchor_pdb_ids),
        }, indent=2, sort_keys=True) + "\n")
    (args.out_root / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n")
    print(canonical_json(summary), flush=True)


if __name__ == "__main__":
    main()
