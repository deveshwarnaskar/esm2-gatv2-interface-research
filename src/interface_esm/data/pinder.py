"""PURPOSE: Load an explicitly selected local PINDER bound receptor/ligand pair.
INPUT: Official index row and local pdbs directory; optional alignment mappings.
OUTPUT: PinderPair with aligned chains, official split and source SHA256 hashes.
SHAPES: Each chain backbone [L,3,3], validity [L,3]; no batching/padding.
MATH: Coordinates stay in their original shared frame; never center chains apart.
PREREQUISITES: CSV dictionaries, file hashes, bound versus apo protein structures.
REFERENCES: https://github.com/pinder-org/pinder (IndexEntry and PinderSystem).
The loader uses holo_R_pdb/holo_L_pdb only. R is assigned target and L binder
for this directed diagnostic; these names do not establish biological roles.
"""
from dataclasses import dataclass
from pathlib import Path
import hashlib
from .alignment import AlignedChain, read_chain

@dataclass(frozen=True)
class PinderPair:
    example_id: str
    pdb_id: str
    split: str
    cluster_id: str
    target: AlignedChain
    binder: AlignedChain
    source_hashes: tuple[str, str]


def load_pair(row, pdb_dir, *, target_chain="R", binder_chain="L",
              target_alignment=None, binder_alignment=None):
    """Use bound files from one index entry; perform no downloads or split creation.

    Blank fixture splits become diagnostic, never silently training data. Pass
    mappings as dict(sequence=..., residue_ids=...) when full sequence is known.
    Input PINDER release/assembly provenance must be retained by the caller.
    """
    required = ("id", "pdb_id", "holo_R_pdb", "holo_L_pdb")
    if any(not isinstance(row.get(k), str) or not row[k].strip() for k in required):
        raise ValueError("Incomplete PINDER index row")
    root = Path(pdb_dir).resolve()
    paths = []
    for name in (row["holo_R_pdb"], row["holo_L_pdb"]):
        if Path(name).name != name or "/" in name or "\\" in name:
            raise ValueError("PINDER filenames must be basenames")
        path = root / name
        if not path.exists():
            path = root / (name + ".gz")
        if path.resolve().parent != root:
            raise ValueError("PINDER path escapes data directory")
        paths.append(path)
    if paths[0].resolve() == paths[1].resolve():
        raise ValueError("Bound partners must use separate files")
    split = row.get("split") or "diagnostic"
    if split not in {"train", "val", "test", "diagnostic"}:
        raise ValueError("Unsupported official split")
    return PinderPair(row["id"], row["pdb_id"].lower(), split, row.get("cluster_id", ""),
        read_chain(paths[0], target_chain, **(target_alignment or {})),
        read_chain(paths[1], binder_chain, **(binder_alignment or {})),
        tuple(hashlib.sha256(p.read_bytes()).hexdigest() for p in paths))
