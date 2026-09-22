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
from collections import Counter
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
    """Original clustering identifiers use one namespace across partner roles."""
    return {("pdb", row["pdb_id"].lower()), ("interface", row["cluster_id"])} | {
        ("chain", row[k]) for k in ("cluster_id_R", "cluster_id_L") if row.get(k)
    }


def file_sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        while chunk := f.read(1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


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


def curate(
    index, cache, output, historical, *, counts=(400, 70, 70), candidate_cap=12000
):
    """Reserve the official test split; do not inspect model scores or optimize it."""
    from esm.data import Alphabet
    import pyarrow.parquet as pq

    torch.set_num_threads(1)
    if Path(output).exists():
        raise FileExistsError("Manifest already locked")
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
            if row_keys(row) & blocked:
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
    cache = Path(cache)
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
        candidates = []
        for _, _, r in sorted(heaps[split], reverse=True):
            if r["pdb_id"] in seen_pdb:
                continue
            seen_pdb.add(r["pdb_id"])
            candidates.append(r)
        total = 0
        with ThreadPoolExecutor(max_workers=4) as pool:
            for start in range(0, len(candidates), 16):
                chunk = candidates[start : start + 16]
                for row, (pair, error) in zip(chunk, pool.map(load, chunk)):
                    if pair is None:
                        excluded.append(dict(id=row["id"], reason=error))
                        continue
                    if total < quota:
                        accepted.append((pair, row))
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
            raise ValueError(f"Insufficient {split} candidates: {total}")
    historical_pairs = [record_to_pair(r) for r in old]
    pairs = [p for p, _ in accepted] + historical_pairs
    rows = [r for _, r in accepted] + [r["provenance"]["official_row"] for r in old]
    print("all-pairs homology screen", len(pairs), "complexes", flush=True)
    groups = sequence_components(
        [c.sequence for p in pairs for c in (p.target, p.binder)]
    )
    components = linked_components(pairs, rows, groups)
    snapshot = dict(records=[pair_to_record(p, (groups[p.target.sequence], groups[p.binder.sequence]), dict(official_row=r)) for p, r in zip(pairs, rows)], components=components, new_count=len(accepted), exclusions=excluded)
    (cache / "screened_candidates.json").write_text(canonical_json(snapshot))
    split_sets = {}
    for p, c in zip(pairs, components):
        split_sets.setdefault(c, set()).add(p.split)
    old_components = set(components[len(accepted) :])
    records = []
    for (p, row), c in zip(accepted, components):
        if c in old_components or len(split_sets[c]) > 1:
            excluded.append(
                dict(
                    id=p.example_id, reason="Historical or cross-split linked component"
                )
            )
            continue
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
                    diagnostic_component=digest(
                        sorted(
                            pairs[i].example_id
                            for i, x in enumerate(components)
                            if x == c
                        )
                    ),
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
    attempt_path = cache / ("curation_attempt_" + digest(list(counts))[:12] + ".json")
    attempt_path.write_text(canonical_json(attempt))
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
    a = p.parse_args()
    curate(a.index, a.cache, a.output, a.historical)
