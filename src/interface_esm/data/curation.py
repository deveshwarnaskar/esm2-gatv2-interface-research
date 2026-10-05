"""PURPOSE: Build a deterministic small native PINDER pilot, with exclusion logs.
BIOLOGICAL MEANING: Hold out homologous partners in either role, not random residues.
INPUT: Pinned upstream mini index (200 records); selected native bound PDB files.
OUTPUT: Immutable JSON manifest, download hashes and an explicit curation report.
SHAPES: Two sequences per complex; retained backbone arrays [L,3,3].
MATH: Connected components link identical PDBs, official interface/chain clusters,
identical sequences and >=30% identity local alignments covering >=80% BOTH chains.
Conflicting official splits are dropped, never reassigned after seeing outcomes.
PREREQUISITES: Connected components, affine-gap alignment, identity vs coverage.
SOURCES: https://github.com/pinder-org/pinder (data release 2024-02)
https://biopython.org/docs/latest/Tutorial/chapter_pairwise.html
https://github.com/soedinglab/MMseqs2 (use scalable clustering for larger datasets).
This bounded sequence screen is not a structural-family/pretraining leakage proof.
"""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import threading
import time
import requests
from Bio.Align import PairwiseAligner, substitution_matrices
import torch
from .pinder import load_pair
from .dataset import pair_to_record, write_manifest, canonical_json, digest
from ..graph import build_interface_graph

PIN = "ebeb28a2f8411363cef722b7d293c978f7442672"
INDEX_URL = f"https://raw.githubusercontent.com/pinder-org/pinder/{PIN}/tests/test_data/pinder_data/mini/index.parquet"
INDEX_SHA256 = "9767a4dddf24f872a13c8241ee876e265cc45a46418709da48e7b09e49ac6d57"
PDB_BASE = "https://pinderdata.org/2024-02/pdbs/"


class SourceUnavailable(RuntimeError):
    """Stop curation when transport fails; do not call a valid PDB an exclusion."""


_source_sessions = threading.local()


def _fetch_bounded(url):
    """Reuse one HTTPS connection per curation worker to avoid proxy CONNECT bursts."""
    session = getattr(_source_sessions, "session", None)
    if session is None:
        session = requests.Session()
        _source_sessions.session = session
    with session.get(url, timeout=30, stream=True) as response:
        response.raise_for_status()
        # iter_content decodes the CDN's gzip transfer encoding. raw.read would
        # cache compressed wire bytes as a .pdb and fail strict parsing.
        chunks = bytearray()
        for chunk in response.iter_content(chunk_size=1024 * 1024):
            chunks.extend(chunk)
            if len(chunks) > 20_000_000:
                raise ValueError("Individual download exceeds 20 MB limit")
        return bytes(chunks)


def download(url, path):
    """Bounded download with transport retries, atomic publication and cache.

    A proxy rejection or timeout is an infrastructure failure, not a biological
    property of the complex. Four failed attempts stop the cohort rather than
    silently altering which examples survive. A genuine 404/410 remains a
    per-complex missing-file exclusion. The official bytes are never modified.
    """
    path = Path(path)
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        for attempt in range(4):
            try:
                raw = _fetch_bounded(url)
                break
            except requests.exceptions.HTTPError as error:
                if error.response is not None and error.response.status_code in (404, 410):
                    raise
                failure = error
            except (requests.exceptions.RequestException, TimeoutError, OSError) as error:
                failure = error
            if attempt == 3:
                raise SourceUnavailable(f"Official source unavailable: {url}") from failure
            time.sleep(min(2 ** attempt, 4))
        if len(raw) > 20_000_000:
            raise ValueError("Individual download exceeds 20 MB limit")
        temporary = path.with_suffix(path.suffix + ".part")
        temporary.write_bytes(raw)
        temporary.replace(path)
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sequence_components(sequences, identity=0.30, coverage=0.80):
    """Small all-pairs screen, O(n^2); transitive groups include both chain roles.

    Identity counts exact matches among aligned residue pairs (gaps excluded).
    Coverage is aligned pairs divided by EACH full observed sequence length.
    BLOSUM62 local alignment, gap open=-10, extension=-0.5, first best alignment.
    Record these settings: this is not a substitute for a large structural audit.
    """
    unique = sorted(set(sequences))
    parent = list(range(len(unique)))
    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    aligner = PairwiseAligner(mode="local", substitution_matrix=substitution_matrices.load("BLOSUM62"),
                              open_gap_score=-10, extend_gap_score=-0.5)
    for i, a in enumerate(unique):
        for j in range(i):
            b = unique[j]
            if min(len(a), len(b))/max(len(a), len(b)) < coverage:
                continue
            # Unrelated low-complexity chains can have no positive local alignment.
            # Do not index an empty result or join them into a homology component.
            alignment = next(iter(aligner.align(a, b)), None)
            if alignment is None:
                continue
            aligned = matches = 0
            for (a0, a1), (b0, b1) in zip(*alignment.aligned):
                aligned += a1-a0
                matches += sum(x == y for x, y in zip(a[a0:a1], b[b0:b1]))
            if aligned and aligned/len(a) >= coverage and aligned/len(b) >= coverage and matches/aligned >= identity:
                parent[find(i)] = find(j)
    members = {}
    for i, sequence in enumerate(unique):
        members.setdefault(find(i), []).append(sequence)
    return {sequence: "seq_" + digest(group)[:16] for group in members.values() for sequence in group}



def domain_aware_homology_stats(a, b, *, aligner=None):
    """Return frozen future-cohort homology statistics or ``None``.

    The relation is the union of the historical >=30% identity / >=80%
    bilateral-coverage rule and the predeclared embedded-domain sensitivity:
    >=40% identity across >=40 aligned residues with >=80% shorter-chain and
    >=40% longer-chain coverage. Local BLOSUM62 and the historical affine-gap
    penalties are retained.
    """
    if not a or not b:
        raise ValueError("nonempty protein sequences required")
    if a == b:
        n = len(a)
        return dict(identity=1.0, aligned=n, shorter_coverage=1.0,
                    longer_coverage=1.0, whole_chain=True,
                    embedded_domain=bool(n >= 40))
    if min(len(a), len(b)) / max(len(a), len(b)) < 0.40:
        return None
    aligner = aligner or PairwiseAligner(
        mode="local", substitution_matrix=substitution_matrices.load("BLOSUM62"),
        open_gap_score=-10, extend_gap_score=-0.5)
    alignment = next(iter(aligner.align(a, b)), None)
    if alignment is None:
        return None
    aligned = matches = 0
    for (a0, a1), (b0, b1) in zip(*alignment.aligned):
        aligned += a1 - a0
        matches += sum(x == y for x, y in zip(a[a0:a1], b[b0:b1]))
    if not aligned:
        return None
    identity = matches / aligned
    shorter_coverage = aligned / min(len(a), len(b))
    longer_coverage = aligned / max(len(a), len(b))
    whole_chain = bool(
        identity >= 0.30
        and aligned / len(a) >= 0.80
        and aligned / len(b) >= 0.80
    )
    embedded_domain = bool(
        identity >= 0.40
        and aligned >= 40
        and shorter_coverage >= 0.80
        and longer_coverage >= 0.40
    )
    if not (whole_chain or embedded_domain):
        return None
    return dict(identity=float(identity), aligned=int(aligned),
                shorter_coverage=float(shorter_coverage),
                longer_coverage=float(longer_coverage),
                whole_chain=whole_chain, embedded_domain=embedded_domain)


def sequence_components_domain_aware(sequences):
    """Cluster sequences under the frozen whole-chain + embedded-domain relation."""
    unique = sorted(set(sequences))
    parent = list(range(len(unique)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    aligner = PairwiseAligner(
        mode="local", substitution_matrix=substitution_matrices.load("BLOSUM62"),
        open_gap_score=-10, extend_gap_score=-0.5)
    comparisons = 0
    for i, a in enumerate(unique):
        for j in range(i):
            comparisons += 1
            if domain_aware_homology_stats(a, unique[j], aligner=aligner):
                parent[find(i)] = find(j)
    members = {}
    for i, sequence in enumerate(unique):
        members.setdefault(find(i), []).append(sequence)
    mapping = {
        sequence: "seq_" + digest(group)[:16]
        for group in members.values()
        for sequence in group
    }
    return mapping, comparisons


def curate(cache, output, *, per_split=8, max_length=256):
    """Fetch by ID order only; exclusions never depend on model performance.

    This uses the upstream development mini index, not a random representative
    draw from all PINDER. Result claims must say small convenience-sample pilot.
    All original split assignments are preserved, and all exclusions are saved.
    """
    import pyarrow.parquet as pq
    torch.set_num_threads(1)
    cache, output = Path(cache), Path(output)
    if output.exists():
        raise FileExistsError("Manifest already locked; choose a new output")
    index_path = cache / "index.parquet"
    index_sha = download(INDEX_URL, index_path)
    if index_sha != INDEX_SHA256:
        raise ValueError("Pinned PINDER index checksum mismatch")
    rows = pq.read_table(index_path).to_pylist()
    accepted, excluded = [], []
    for split in ("train", "val", "test"):
        candidates = sorted((r for r in rows if r["split"] == split), key=lambda r: digest(r["id"]))
        for row in candidates:
            if sum(p.split == split for p, _ in accepted) >= per_split:
                break
            if row.get("uniprot_R") == row.get("uniprot_L") and row.get("uniprot_R") not in {None, "", "UNDEFINED"}:
                excluded.append(dict(id=row["id"], split=split, reason="Same-UniProt partners risk label copying"))
                continue
            try:
                for key in ("holo_R_pdb", "holo_L_pdb"):
                    name = row[key]
                    if Path(name).name != name or "/" in name or "\\" in name:
                        raise ValueError("Invalid source filename")
                    download(PDB_BASE + name, cache / "pdbs" / name)
                pair = load_pair(row, cache / "pdbs")
                if not all(20 <= len(c.sequence) <= max_length for c in (pair.target, pair.binder)):
                    raise ValueError("Length outside 20..max_length")
                within = sequence_components([pair.target.sequence, pair.binder.sequence])
                if within[pair.target.sequence] == within[pair.binder.sequence]:
                    raise ValueError("Homologous partners risk copying hidden binder labels from target")
                graph = build_interface_graph(pair.target.backbone[pair.target.atom_mask[:,1],1],
                                              pair.binder.backbone[pair.binder.atom_mask[:,1],1])
                if graph.edge_index.shape[1] < 1:
                    raise ValueError("No CA contacts")
                accepted.append((pair, row))
                print(f"accepted {split}: {pair.example_id}", flush=True)
            except (ValueError, OSError) as error:
                excluded.append(dict(id=row["id"], split=split, reason=str(error)))
    if not accepted:
        raise ValueError("No usable complexes; inspect downloads/curation")
    groups = sequence_components([c.sequence for p, _ in accepted for c in (p.target, p.binder)])
    # Union all links, including chain clusters from the official PINDER index.
    parents = list(range(len(accepted)))
    def find(i):
        while parents[i] != i:
            parents[i] = parents[parents[i]]
            i = parents[i]
        return i
    seen = {}
    for i, (p, row) in enumerate(accepted):
        keys = [("pdb", p.pdb_id), ("interface", p.cluster_id)]
        keys += [("chain", row[k]) for k in ("cluster_id_R", "cluster_id_L") if row.get(k)]
        keys += [("sequence", groups[c.sequence]) for c in (p.target, p.binder)]
        keys += [("hash", h) for h in p.source_hashes]
        for key in keys:
            if key in seen:
                parents[find(i)] = find(seen[key])
            seen[key] = i
    component_splits = {}
    for i, (p, _) in enumerate(accepted):
        component_splits.setdefault(find(i), set()).add(p.split)
    records = []
    for i, (p, row) in enumerate(accepted):
        if len(component_splits[find(i)]) > 1:
            excluded.append(dict(id=p.example_id, split=p.split, reason="Cross-split linked component"))
            continue
        records.append(pair_to_record(p, (groups[p.target.sequence], groups[p.binder.sequence]),
            dict(dataset="PINDER 2024-02", index_url=INDEX_URL, index_sha256=index_sha,
                 pdb_urls=[PDB_BASE+row[k] for k in ("holo_R_pdb", "holo_L_pdb")],
                 official_row=row, sequence_policy="observed polymer, no SEQRES reconstruction")))
    counts = Counter(r["split"] for r in records)
    if any(counts[s] < 2 for s in ("train", "val", "test")):
        raise ValueError(f"Insufficient separated examples: {counts}; increase bounded sample")
    metadata = dict(purpose="convenience-sample pilot, not a full PINDER benchmark", per_split_requested=per_split,
        max_length=max_length, source_commit=PIN, index_sha256=index_sha, counts=dict(counts),
        clustering=dict(identity=0.30, coverage_both=0.80, matrix="BLOSUM62", gap_open=-10, gap_extend=-0.5),
        exclusions=excluded, remaining_risks=["remote/structural homology", "ESM pretraining overlap", "observed sequence truncation", "upstream benchmark selection bias"])
    sha = write_manifest(records, output, metadata=metadata)
    print(canonical_json(dict(manifest_sha256=sha, counts=dict(counts), exclusions=len(excluded))), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--per-split", type=int, default=8)
    parser.add_argument("--max-length", type=int, default=256)
    args = parser.parse_args()
    if args.per_split < 2 or args.max_length < 20:
        parser.error("Need >=2 candidates per split and max_length >=20")
    curate(args.cache, args.output, per_split=args.per_split, max_length=args.max_length)

if __name__ == "__main__":
    main()
