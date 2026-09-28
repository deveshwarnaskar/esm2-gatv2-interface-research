"""PURPOSE: Curate a larger cohort from the full release index, excluding past work.
BIOLOGICAL MEANING: Separate complexes/families, not individual residue labels.
INPUT: Pinned full PINDER parquet, historical manifests, bounded download cache.
OUTPUT: One immutable manifest with original train/val/test labels and exclusions.
SHAPES: Each chain [L,3,3] backbone plus [L,3] atom-validity mask.
MATH: Deterministic hash ordering; connected components link both chain roles by
30% identity/80% coverage, original clusters, PDB IDs and source hashes. Components
crossing splits or touching historical examples are excluded before model fitting.
PREREQUISITES: Parquet batches, hashes, connected components, homology leakage.
SOURCES: https://pinder-org.github.io/pinder/readme.html ;
https://github.com/pinder-org/pinder ; https://github.com/soedinglab/MMseqs2
LIMIT: bounded pairwise sequence screening, not proof against structural homology
or foundation-model pretraining overlap. Final test is reserved, never scored here.
"""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import hashlib
import heapq
from pathlib import Path
from Bio.PDB.PDBExceptions import PDBConstructionException
import torch
from .curation import download, sequence_components, PDB_BASE
from .dataset import (
    digest,
    read_manifest,
    record_to_pair,
    pair_to_record,
    write_manifest,
    canonical_json,
)
from .pinder import load_pair
from .interfaces import prepare_interface

INDEX_SHA = "ced1936c4f36ea79161579df8d4b23bb4862b9c88f30af9defeeb85af99adac4"
METADATA_SHA = "3e3cfdc21d6c685891d6732edda13fea9d5566d056dfea56a2ae902ab80b4e6c"
INDEX_URL = "https://pinderdata.org/2024-02/index.parquet"
COLUMNS = [
    "id",
    "split",
    "pdb_id",
    "cluster_id",
    "cluster_id_R",
    "cluster_id_L",
    "uniprot_R",
    "uniprot_L",
    "holo_R_pdb",
    "holo_L_pdb",
]


def row_keys(row):
    """Original cluster IDs share a namespace across chain roles.

    Missing/undefined IDs are not families: joining all such rows would create
    an artificial giant component. PDB IDs and real cluster IDs still connect
    rows transitively, even when a chain switches receptor/ligand role.
    """
    def known(value):
        return isinstance(value, str) and value.strip() and value.strip().upper() not in {
            "UNDEFINED", "UNKNOWN", "NA", "N/A", "NONE",
        }

    keys = set()
    if known(row.get("pdb_id")):
        keys.add(("pdb", row["pdb_id"].lower()))
    if known(row.get("cluster_id")):
        keys.add(("interface", row["cluster_id"]))
    keys.update(
        ("chain", row[k])
        for k in ("cluster_id_R", "cluster_id_L")
        if known(row.get(k))
    )
    return keys


def file_sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        while chunk := f.read(1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


def write_evidence_once(path, value):
    """An attempted cohort is evidence too; never replace an earlier failure."""
    path = Path(path)
    content = canonical_json(value) + "\n"
    if path.exists():
        if path.read_text(encoding="utf-8") != content:
            raise FileExistsError(f"Different evidence already exists: {path}")
        return
    with path.open("x", encoding="utf-8") as stream:
        stream.write(content)


def record_prefilter_failure(cache, counts, accepted, excluded, scanned, split, candidate_cap):
    """Keep an immutable early quota failure before any component/model decision."""
    attempt = dict(
        status="insufficient_prefilter_candidates",
        requested=list(counts),
        failed_split=split,
        accepted=dict(Counter(pair.split for pair, _ in accepted)),
        accepted_ids=[pair.example_id for pair, _ in accepted],
        exclusions=excluded,
        scanned=dict(scanned),
        candidate_cap=candidate_cap,
        index_sha256=INDEX_SHA,
        metadata_sha256=METADATA_SHA,
    )
    path = Path(cache) / (
        "curation_prefilter_attempt_" + digest(list(counts))[:12] + "_"
        + digest(attempt)[:12] + ".json"
    )
    write_evidence_once(path, attempt)
    return path


def linked_components(pairs, rows, groups):
    """Return component IDs joining sequence, structure-source and official keys."""
    parents = list(range(len(pairs)))

    def find(i):
        while parents[i] != i:
            parents[i] = parents[parents[i]]
            i = parents[i]
        return i

    seen = {}
    for i, (pair, row) in enumerate(zip(pairs, rows)):
        keys = row_keys(row) | {
            ("homology", groups[c.sequence]) for c in (pair.target, pair.binder)
        }
        keys |= {("hash", h) for h in pair.source_hashes}
        for key in sorted(keys):
            if key in seen:
                parents[find(i)] = find(seen[key])
            seen[key] = i
    return [find(i) for i in range(len(pairs))]


def separated_components(pairs, rows, groups, new_count):
    """Keep whole components only when they touch one official split and no past run.

    A component is the statistical unit. Filtering records one by one can leave
    a related partner in another split, or assign distinct family IDs to linked
    examples. This function makes the decision before the manifest is written.
    Historical records are appended after the new records and can only exclude.
    """
    if len(pairs) != len(rows) or not 0 <= new_count <= len(pairs):
        raise ValueError("Invalid component inputs")
    labels = linked_components(pairs, rows, groups)
    members = defaultdict(list)
    for index, label in enumerate(labels):
        members[label].append(index)
    keep, rejected, component_ids = [], [], {}
    for indices in members.values():
        id_ = digest(sorted(pairs[i].example_id for i in indices))
        splits = {pairs[i].split for i in indices}
        reason = (
            "Historical linked component" if any(i >= new_count for i in indices)
            else "Cross-split linked component" if len(splits) != 1
            else None
        )
        for i in indices:
            component_ids[i] = id_
            if i >= new_count:
                continue
            if reason:
                rejected.append(dict(id=pairs[i].example_id, split=pairs[i].split,
                                     component=id_, reason=reason))
            else:
                keep.append(i)
    return keep, component_ids, rejected, labels


def curate(
    index, cache, output, historical, *, counts=(640, 120, 120), candidate_cap=12000
):
    """Build a larger separated cohort without scoring the reserved test split.

    Learn: the candidate quota is a *pre-filter* budget, not the final sample
    size. Components are formed from both partners across the new and historical
    cohorts. A failed input or a contaminated component never turns into a
    smaller, misleadingly frozen manifest. Read the PINDER index and the split
    validator before changing thresholds; do not tune them using model scores.
    """
    from esm.data import Alphabet
    import pyarrow.parquet as pq

    torch.set_num_threads(1)
    if Path(output).exists():
        raise FileExistsError("Manifest already locked")
    if len(counts) != 3 or min(counts) < 1 or candidate_cap < max(counts):
        raise ValueError("Need three positive candidate quotas within the cap")
    cache = Path(cache)
    cache.mkdir(parents=True, exist_ok=True)
    if file_sha(index) != INDEX_SHA:
        raise ValueError("Full release index checksum mismatch")
    old = {}
    for path in historical:
        for r in read_manifest(path)["payload"]["records"]:
            old[r["example_id"]] = r
    old = list(old.values())
    blocked = set().union(*(row_keys(r["provenance"]["official_row"]) for r in old))
    # Use released metadata before downloading; repeat strict coordinate checks later.
    import pyarrow.compute as pc

    metadata_path = Path(index).with_name("metadata.parquet")
    if file_sha(metadata_path) != METADATA_SHA:
        raise ValueError("Metadata checksum mismatch")
    lengths = pq.read_table(
        metadata_path, columns=["id", "length_resolved_1", "length_resolved_2"]
    )
    a, b = lengths["length_resolved_1"], lengths["length_resolved_2"]
    valid = pc.and_(
        pc.and_(pc.greater_equal(a, 30), pc.less_equal(a, 256)),
        pc.and_(pc.greater_equal(b, 30), pc.less_equal(b, 256)),
    )
    valid = pc.and_(valid, pc.less_equal(pc.add(a, b), 384))
    eligible_ids = set(lengths.filter(valid)["id"].to_pylist())
    del lengths
    print("metadata length-eligible", len(eligible_ids), flush=True)
    heaps = {s: [] for s in ("train", "val", "test")}
    scanned = Counter()
    for batch in pq.ParquetFile(index).iter_batches(batch_size=8192, columns=COLUMNS):
        for row in batch.to_pylist():
            split = row["split"]
            if split not in heaps:
                continue
            scanned[split] += 1
            if row["id"] not in eligible_ids:
                continue
            keys = row_keys(row)
            if (not any(kind == "pdb" for kind, _ in keys)
                    or not any(kind == "interface" for kind, _ in keys)
                    or keys & blocked):
                continue
            if row["uniprot_R"] == row["uniprot_L"] and row["uniprot_R"] not in {
                "",
                "UNDEFINED",
                None,
            }:
                continue
            rank = int(digest(["diagnosis-2026", row["id"]]), 16)
            entry = (-rank, row["id"], row)
            h = heaps[split]
            if len(h) < candidate_cap:
                heapq.heappush(h, entry)
            elif entry > h[0]:
                heapq.heapreplace(h, entry)
    print("index screened", dict(scanned), flush=True)
    alphabet = Alphabet.from_architecture("ESM-1b")

    def load(row):
        try:
            for key in ("holo_R_pdb", "holo_L_pdb"):
                name = row[key]
                if Path(name).name != name or "/" in name or "\\" in name:
                    raise ValueError("Unsafe filename")
                download(PDB_BASE + name, cache / "pdbs" / name)
            p = load_pair(row, cache / "pdbs")
            lengths = [len(c.sequence) for c in (p.target, p.binder)]
            if min(lengths) < 30 or max(lengths) > 256 or sum(lengths) > 384:
                raise ValueError("Length outside bounded cohort")
            within = sequence_components([p.target.sequence, p.binder.sequence])
            if within[p.target.sequence] == within[p.binder.sequence]:
                raise ValueError("Homologous partners")
            x = prepare_interface(p, alphabet)
            if int(x.mask.sum()) < 5:
                raise ValueError("Fewer than five native interface residues")
            return p, None
        except (ValueError, OSError, IndexError, PDBConstructionException) as e:
            return None, str(e)

    accepted = []
    excluded = []
    seen_pdb = set()
    for split, quota in zip(heaps, counts):
        candidates = [r for _, _, r in sorted(heaps[split], reverse=True)]
        total = 0
        with ThreadPoolExecutor(max_workers=4) as pool:
            for start in range(0, len(candidates), 16):
                chunk = candidates[start : start + 16]
                for row, (pair, error) in zip(chunk, pool.map(load, chunk)):
                    if row["pdb_id"].lower() in seen_pdb:
                        excluded.append(dict(id=row["id"], split=split,
                                             reason="PDB already selected"))
                        continue
                    if pair is None:
                        excluded.append(dict(id=row["id"], split=split, reason=error))
                        continue
                    if total < quota:
                        accepted.append((pair, row))
                        seen_pdb.add(row["pdb_id"].lower())
                        total += 1
                (cache / "curation_progress.json").write_text(
                    canonical_json(
                        dict(split=split, accepted=total, exclusions=excluded)
                    )
                )
                print(split, total, "/", quota, flush=True)
                if total >= quota:
                    break
        if total < quota:
            record_prefilter_failure(
                cache, counts, accepted, excluded, scanned, split, candidate_cap
            )
            raise ValueError(f"Insufficient {split} candidates: {total}")
    historical_pairs = [record_to_pair(r) for r in old]
    pairs = [p for p, _ in accepted] + historical_pairs
    rows = [r for _, r in accepted] + [r["provenance"]["official_row"] for r in old]
    print("all-pairs homology screen", len(pairs), "complexes", flush=True)
    groups = sequence_components(
        [c.sequence for p in pairs for c in (p.target, p.binder)]
    )
    keep, component_ids, component_exclusions, components = separated_components(
        pairs, rows, groups, len(accepted)
    )
    excluded.extend(component_exclusions)
    snapshot = dict(records=[pair_to_record(p, (groups[p.target.sequence], groups[p.binder.sequence]), dict(official_row=r)) for p, r in zip(pairs, rows)], components=components, new_count=len(accepted), exclusions=excluded)
    write_evidence_once(
        cache / ("screened_candidates_" + digest(list(counts))[:12]
                 + "_" + digest(snapshot)[:12] + ".json"), snapshot
    )
    records = []
    for i in keep:
        p, row = accepted[i]
        records.append(
            pair_to_record(
                p,
                (groups[p.target.sequence], groups[p.binder.sequence]),
                dict(
                    dataset="PINDER 2024-02 full index",
                    index_url=INDEX_URL,
                    index_sha256=INDEX_SHA,
                    pdb_urls=[PDB_BASE + row[k] for k in ("holo_R_pdb", "holo_L_pdb")],
                    official_row=row,
                    diagnostic_component=component_ids[i],
                ),
            )
        )
    retained = Counter(r["split"] for r in records)
    # Preserve exclusion evidence even if the minimum sample-size contract fails.
    attempt = dict(
        requested=list(counts),
        retained=dict(retained),
        exclusions=excluded,
        index_sha256=INDEX_SHA,
        metadata_sha256=METADATA_SHA,
    )
    attempt_path = cache / ("curation_attempt_" + digest(list(counts))[:12]
                            + "_" + digest(attempt)[:12] + ".json")
    write_evidence_once(attempt_path, attempt)
    if retained["train"] < 200 or min(retained["val"], retained["test"]) < 30:
        raise ValueError(f"Cohort too small after leakage filtering: {retained}")
    sha = write_manifest(
        records,
        output,
        metadata=dict(
            purpose="geometry diagnosis; final test reserved",
            index_url=INDEX_URL,
            index_sha256=INDEX_SHA,
            metadata_sha256=file_sha(metadata_path),
            counts=dict(retained),
            requested=list(counts),
            historical_manifest_hashes=[read_manifest(p)["sha256"] for p in historical],
            exclusions=excluded,
            sequence_identity=0.30,
            coverage_both=0.80,
            max_chain_length=256,
            max_sum_length=384,
            one_complex_per_pdb=True,
            remaining_risks=[
                "remote structural homology",
                "pretraining overlap",
                "bounded length selection",
            ],
        ),
    )
    print(canonical_json(dict(sha256=sha, counts=dict(retained))), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--index", required=True)
    p.add_argument("--cache", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--historical", nargs="+", required=True)
    p.add_argument("--counts", nargs=3, type=int, default=(640, 120, 120),
                   metavar=("TRAIN", "VAL", "TEST"),
                   help="Pre-filter candidate quotas; components are screened afterward")
    a = p.parse_args()
    curate(a.index, a.cache, a.output, a.historical, counts=tuple(a.counts))
