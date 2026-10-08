#!/usr/bin/env python3
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import multiprocessing as mp
from collections import Counter, defaultdict
from pathlib import Path

from Bio.Align import PairwiseAligner, substitution_matrices

ROOT = Path(__file__).resolve().parents[2]
AA20 = set("ACDEFGHIKLMNPQRSTVWY")

V2 = ROOT / "results/external_binder_family_screen_v2_20261006/manifest.json"
V5 = ROOT / "results/external_binder_family_screen_v5_20261006/manifest.json"
HISTORY = ROOT / "results/post_release_initial_20260930/historical_exclusion_catalog.json.gz"
POST64 = [
    ROOT / f"results/post_release_independent_20261001/manifest.json.gz.part0{i}"
    for i in range(3)
]
FUTURE = ROOT / "results/post_release_future_20261001/manifest.json.gz"
DOCK = ROOT / "results/dockground_successor_family_screen_20261005/family_components.json"


def load_gz(path: Path):
    with gzip.open(path, "rt") as handle:
        return json.load(handle)


def load_parts(paths: list[Path]):
    return json.loads(gzip.decompress(b"".join(path.read_bytes() for path in paths)).decode())


def require_sequence(sequence: str, label: str) -> str:
    sequence = (sequence or "").strip().upper()
    if not sequence or not set(sequence) <= AA20:
        raise ValueError(f"noncanonical sequence for {label}")
    return sequence


def homologous(a: str, b: str, aligner: PairwiseAligner):
    if a == b:
        n = len(a)
        return {
            "identity": 1.0,
            "aligned": n,
            "shorter_coverage": 1.0,
            "longer_coverage": 1.0,
            "whole_chain": True,
            "embedded_domain": n >= 40,
        }
    if min(len(a), len(b)) / max(len(a), len(b)) < 0.40:
        return None
    alignment = next(iter(aligner.align(a, b)), None)
    if alignment is None:
        return None
    aligned = matches = 0
    for (a0, a1), (b0, b1) in zip(*alignment.aligned):
        aligned += int(a1 - a0)
        matches += sum(x == y for x, y in zip(a[a0:a1], b[b0:b1]))
    if not aligned:
        return None
    identity = matches / aligned
    shorter_coverage = aligned / min(len(a), len(b))
    longer_coverage = aligned / max(len(a), len(b))
    whole_chain = (
        identity >= 0.30
        and aligned / len(a) >= 0.80
        and aligned / len(b) >= 0.80
    )
    embedded_domain = (
        identity >= 0.40
        and aligned >= 40
        and shorter_coverage >= 0.80
        and longer_coverage >= 0.40
    )
    if not (whole_chain or embedded_domain):
        return None
    return {
        "identity": float(identity),
        "aligned": int(aligned),
        "shorter_coverage": float(shorter_coverage),
        "longer_coverage": float(longer_coverage),
        "whole_chain": bool(whole_chain),
        "embedded_domain": bool(embedded_domain),
    }


_WORKER_ANCHORS = None
_WORKER_ALIGNER = None


def _init_anchor_worker(anchor_items):
    global _WORKER_ANCHORS, _WORKER_ALIGNER
    _WORKER_ANCHORS = anchor_items
    _WORKER_ALIGNER = PairwiseAligner(
        mode="local",
        substitution_matrix=substitution_matrices.load("BLOSUM62"),
        open_gap_score=-10,
        extend_gap_score=-0.5,
    )


def _screen_accession(item):
    accession, sequence = item
    hits = []
    alignments = 0
    for anchor_sequence, labels in _WORKER_ANCHORS:
        if min(len(sequence), len(anchor_sequence)) / max(len(sequence), len(anchor_sequence)) < 0.40:
            continue
        alignments += 1
        stats = homologous(sequence, anchor_sequence, _WORKER_ALIGNER)
        if stats:
            hits.append(
                {
                    "anchor_labels": labels,
                    "anchor_sequence_sha256": hashlib.sha256(anchor_sequence.encode()).hexdigest(),
                    **stats,
                }
            )
    return accession, {
        "sequence_sha256": hashlib.sha256(sequence.encode()).hexdigest(),
        "length": len(sequence),
        "anchor_tainted": bool(hits),
        "anchor_hits": hits,
    }, alignments


class DSU:
    def __init__(self, n: int):
        self.parent = list(range(n))

    def find(self, i: int) -> int:
        while self.parent[i] != i:
            self.parent[i] = self.parent[self.parent[i]]
            i = self.parent[i]
        return i

    def union(self, a: int, b: int) -> None:
        a, b = self.find(a), self.find(b)
        if a != b:
            self.parent[b] = a


def build_components(accessions: set[str], sequences: dict[str, str], aligner: PairwiseAligner):
    items = sorted(accessions)
    dsu = DSU(len(items))
    pair_checks = alignments = 0
    for i, left in enumerate(items):
        a = sequences[left]
        for j in range(i):
            right = items[j]
            b = sequences[right]
            pair_checks += 1
            if min(len(a), len(b)) / max(len(a), len(b)) < 0.40:
                continue
            alignments += 1
            if homologous(a, b, aligner):
                dsu.union(i, j)
    grouped: dict[int, list[str]] = defaultdict(list)
    for i, accession in enumerate(items):
        grouped[dsu.find(i)].append(accession)
    components = []
    mapping = {}
    for members in grouped.values():
        members = sorted(members)
        family_id = hashlib.sha256(
            json.dumps(members, separators=(",", ":")).encode()
        ).hexdigest()[:20]
        components.append({"family_id": family_id, "members": members})
        for accession in members:
            mapping[accession] = family_id
    components.sort(key=lambda x: x["family_id"])
    return components, mapping, pair_checks, alignments


def confirmation_feasible(clean_units, mutation_family, partner_family):
    # Splits must keep both mutation-family and partner-family nodes disjoint.
    nodes = set()
    edges = []
    for unit in clean_units:
        m = "M:" + mutation_family[unit["protein"]]
        p1 = "P:" + partner_family[unit["increase_partner"]]
        p2 = "P:" + partner_family[unit["decrease_partner"]]
        nodes.update((m, p1, p2))
        edges.extend(((m, p1), (m, p2)))
    nodes = sorted(nodes)
    index = {node: i for i, node in enumerate(nodes)}
    dsu = DSU(len(nodes))
    for a, b in edges:
        dsu.union(index[a], index[b])
    groups: dict[int, set[str]] = defaultdict(set)
    for node in nodes:
        groups[dsu.find(index[node])].add(node)
    data_components = []
    for group in groups.values():
        m_count = sum(node.startswith("M:") for node in group)
        p_count = sum(node.startswith("P:") for node in group)
        data_components.append({"mutation_families": m_count, "partner_families": p_count})
    total_m = len(set(mutation_family.values()))
    total_p = len(set(partner_family.values()))
    # Dynamic program over possible family counts in a held-out union of connected components.
    reachable = {(0, 0)}
    for component in data_components:
        dm = component["mutation_families"]
        dp = component["partner_families"]
        reachable |= {(m + dm, p + dp) for m, p in list(reachable)}
    feasible = any(
        m >= 3 and p >= 4 and total_m - m >= 5 and total_p - p >= 8
        for m, p in reachable
    )
    return feasible, sorted(data_components, key=lambda x: (x["mutation_families"], x["partner_families"]), reverse=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cases", required=True)
    parser.add_argument("--sequences", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()

    cases = json.loads(Path(args.cases).read_text())["examples"]
    sequence_payload = json.loads(Path(args.sequences).read_text())
    sequences = {
        accession: require_sequence(sequence, accession)
        for accession, sequence in sequence_payload["sequences"].items()
    }

    v2 = json.load(open(V2))
    v5 = json.load(open(V5))
    historical = load_gz(HISTORY)
    post64 = load_parts(POST64)
    future = load_gz(FUTURE)
    dock = json.load(open(DOCK))

    anchors: dict[str, set[str]] = defaultdict(set)
    anchor_pdb_ids: set[str] = set()
    anchor_counts = Counter()

    def add_anchor(label: str, pdb_id, seqs) -> None:
        anchor_counts[label] += 1
        if pdb_id:
            anchor_pdb_ids.add(str(pdb_id).lower())
        for sequence in seqs:
            sequence = require_sequence(sequence, f"{label}:{pdb_id}")
            anchors[sequence].add(f"{label}:{pdb_id}")

    for record in historical["records"]:
        add_anchor(
            "historical_" + str(record.get("official_row", {}).get("split", "unknown")),
            record.get("pdb_id"),
            record["sequences"],
        )
    for record in post64["payload"]["records"]:
        add_anchor("post64", record["pdb_id"], [record["target"]["sequence"], record["binder"]["sequence"]])
    for record in future["payload"]["records"]:
        add_anchor("future18", record["pdb_id"], [record["target"]["sequence"], record["binder"]["sequence"]])
    for component in dock["clean_components"]:
        for member in component["members"]:
            for pdb_id in member.get("direct_pdb_ids", []):
                anchor_pdb_ids.add(pdb_id.lower())
            add_anchor("dockground26", member["pdb_id"], [member["target_sequence"], member["binder_sequence"]])
    for record in v2["records"]:
        add_anchor(
            "external_v2_" + record["source"],
            record.get("pdb_id"),
            [x["sequence"] for x in record.get("binder_chains", [])]
            + [x["sequence"] for x in record.get("target_chains", [])],
        )
    for component in v5["clean_union_components"]:
        for member in component["members"]:
            add_anchor(
                "external_v5_clean",
                member.get("pdb_id"),
                [x["sequence"] for x in member["chains"]],
            )

    aligner = PairwiseAligner(
        mode="local",
        substitution_matrix=substitution_matrices.load("BLOSUM62"),
        open_gap_score=-10,
        extend_gap_score=-0.5,
    )
    anchor_items = sorted((sequence, sorted(labels)) for sequence, labels in anchors.items())

    # Freeze eligibility to all-UniProt, successfully resolved cases only.
    resolved_cases = []
    excluded_cases = []
    needed_accessions: set[str] = set()
    for case in cases:
        identifiers = [case["protein"], *case["increase_partners"], *case["decrease_partners"]]
        if not all(identifier.startswith("uniprotkb:") for identifier in identifiers):
            excluded_cases.append({"case": case, "reason": "non_uniprot_identifier"})
            continue
        accessions = [identifier.split(":", 1)[1] for identifier in identifiers]
        missing = sorted(set(accessions) - set(sequences))
        if missing:
            excluded_cases.append({"case": case, "reason": "unresolved_uniprot", "missing": missing})
            continue
        normalized = {
            **case,
            "protein": accessions[0],
            "increase_partners": [x.split(":", 1)[1] for x in case["increase_partners"]],
            "decrease_partners": [x.split(":", 1)[1] for x in case["decrease_partners"]],
        }
        resolved_cases.append(normalized)
        needed_accessions.update(accessions)

    # Screen each unique candidate sequence exactly once against the protected history.
    # Multiprocessing only changes runtime; every worker uses the same frozen homology function.
    sequence_screen = {}
    anchor_pair_checks = len(needed_accessions) * len(anchor_items)
    anchor_alignments = 0
    screen_items = [(accession, sequences[accession]) for accession in sorted(needed_accessions)]
    if args.workers > 1:
        context = mp.get_context("fork")
        with context.Pool(
            processes=args.workers,
            initializer=_init_anchor_worker,
            initargs=(anchor_items,),
        ) as pool:
            screened_rows = pool.map(_screen_accession, screen_items)
    else:
        _init_anchor_worker(anchor_items)
        screened_rows = [_screen_accession(item) for item in screen_items]
    for accession, row, alignments in screened_rows:
        sequence_screen[accession] = row
        anchor_alignments += alignments

    units = []
    clean_case_keys = set()
    for case in resolved_cases:
        case_key = f"{case['protein']}:{case['position']}:{case['wt']}>{case['mut']}|PMID:{case['pmid']}"
        for increase_partner in case["increase_partners"]:
            for decrease_partner in case["decrease_partners"]:
                participants = [case["protein"], increase_partner, decrease_partner]
                tainted = any(sequence_screen[x]["anchor_tainted"] for x in participants)
                unit = {
                    "case_key": case_key,
                    "protein": case["protein"],
                    "position": case["position"],
                    "wt": case["wt"],
                    "mut": case["mut"],
                    "pmid": case["pmid"],
                    "increase_partner": increase_partner,
                    "decrease_partner": decrease_partner,
                    "anchor_tainted": tainted,
                }
                units.append(unit)
                if not tainted:
                    clean_case_keys.add(case_key)

    clean_units = [unit for unit in units if not unit["anchor_tainted"]]
    clean_mutated = {unit["protein"] for unit in clean_units}
    clean_partners = {
        partner
        for unit in clean_units
        for partner in (unit["increase_partner"], unit["decrease_partner"])
    }
    mutation_components, mutation_family, mutation_pair_checks, mutation_alignments = build_components(
        clean_mutated, sequences, aligner
    )
    partner_components, partner_family, partner_pair_checks, partner_alignments = build_components(
        clean_partners, sequences, aligner
    )

    if clean_units:
        confirmation_ok, data_components = confirmation_feasible(clean_units, mutation_family, partner_family)
    else:
        confirmation_ok, data_components = False, []

    counts = {
        "source_cases": len(cases),
        "resolved_all_uniprot_cases": len(resolved_cases),
        "excluded_cases": len(excluded_cases),
        "needed_resolved_accessions": len(needed_accessions),
        "anchor_clean_accessions": sum(not row["anchor_tainted"] for row in sequence_screen.values()),
        "anchor_tainted_accessions": sum(row["anchor_tainted"] for row in sequence_screen.values()),
        "candidate_sign_reversal_units": len(units),
        "clean_sign_reversal_units": len(clean_units),
        "clean_mutation_publication_cases": len(clean_case_keys),
        "clean_mutated_proteins": len(clean_mutated),
        "clean_partner_proteins": len(clean_partners),
        "clean_mutated_protein_family_components": len(mutation_components),
        "clean_partner_family_components": len(partner_components),
        "data_connected_components": len(data_components),
        "anchor_sequence_count": len(anchors),
        "anchor_pair_checks": anchor_pair_checks,
        "anchor_alignments_run": anchor_alignments,
        "mutation_family_pair_checks": mutation_pair_checks,
        "mutation_family_alignments_run": mutation_alignments,
        "partner_family_pair_checks": partner_pair_checks,
        "partner_family_alignments_run": partner_alignments,
    }
    gate_conditions = {
        "at_least_8_mutated_family_components": len(mutation_components) >= 8,
        "at_least_12_partner_family_components": len(partner_components) >= 12,
        "at_least_20_clean_cases": len(clean_case_keys) >= 20,
        "confirmation_split_feasible": confirmation_ok,
    }
    passed = all(gate_conditions.values())
    summary = {
        "schema_version": 1,
        "status": "V7_INTACT_FAMILY_GATE_PASS" if passed else "V7_INTACT_FAMILY_GATE_FAIL",
        "score_blind_family_screen": True,
        "model_outputs_read": False,
        "novelty_claim": "NONE",
        "counts": counts,
        "gate_conditions": gate_conditions,
        "homology_rule": {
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
        },
        "minimums": {
            "mutated_family_components": 8,
            "partner_family_components": 12,
            "clean_cases": 20,
            "confirmation_mutated_families": 3,
            "confirmation_partner_families": 4,
            "remaining_mutated_families": 5,
            "remaining_partner_families": 8,
        },
        "decision": (
            "family-separated sign-reversal benchmark is feasible; structure and exact-collision gates remain"
            if passed
            else "frozen public sign-reversal route fails the predeclared family gate; do not relax criteria"
        ),
    }

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    (outdir / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    (outdir / "screen.json").write_text(
        json.dumps(
            {
                "summary": summary,
                "excluded_cases": excluded_cases,
                "sequence_screen": sequence_screen,
                "units": units,
                "mutation_components": mutation_components,
                "partner_components": partner_components,
                "data_components": data_components,
            },
            indent=2,
            sort_keys=True,
        )
        + "\n"
    )
    print(json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
