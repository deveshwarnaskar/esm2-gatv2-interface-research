"""PURPOSE: Deterministic, portable real-complex manifests and ragged minibatches.
BIOLOGICAL MEANING: Each example is one bound pair, never independent residues
randomly divided between train and test. Unresolved atoms remain explicitly masked.
INPUT: JSON manifest with aligned chains, split/family labels and provenance.
OUTPUT: Sample objects, each containing one InterfaceExample and its identity.
SHAPES: List of B examples; each tokens [1,L+2], graph [2,E], labels [1,L+2].
MATH: Mask seed = SHA256(mask_seed, epoch, example ID); choose ceil(fraction*K)
from K native interface positions, at least one. Evaluation fixes epoch=0.
PREREQUISITES: JSON, hashes, Dataset/DataLoader, ragged lists, deterministic RNG.
SOURCES: https://github.com/pinder-org/pinder ; original ESM tokenizer:
https://github.com/facebookresearch/esm/blob/main/esm/data.py
PyTorch data API: https://pytorch.org/docs/stable/data.html
"""
from dataclasses import asdict, dataclass, replace
import hashlib
import json
import math
from pathlib import Path
import torch
from torch.utils.data import Dataset, DataLoader
from .alignment import AlignedChain
from .pinder import PinderPair
from .interfaces import InterfaceExample, prepare_interface
from .splits import validate_splits
from ..objectives import mask_residues


def canonical_json(value):
    """Stable bytes: dictionary insertion order never changes a manifest digest."""
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def digest(value):
    return hashlib.sha256(canonical_json(value).encode()).hexdigest()


def pair_to_record(pair, groups, provenance):
    """Serialize tensors as portable lists; retain both sequence scopes."""
    raw = asdict(pair)
    for role in ("target", "binder"):
        raw[role]["backbone"] = getattr(pair, role).backbone.tolist()
        raw[role]["atom_mask"] = getattr(pair, role).atom_mask.tolist()
    raw["homology_groups"] = list(groups)
    raw["provenance"] = provenance
    return raw


def record_to_pair(raw):
    chains = {}
    for role in ("target", "binder"):
        c = raw[role]
        chains[role] = AlignedChain(c["sequence"], tuple(tuple(x) for x in c["residue_ids"]),
            torch.tensor(c["backbone"], dtype=torch.float32),
            torch.tensor(c["atom_mask"], dtype=torch.bool), c["sequence_scope"])
        chains[role].validate()
    return PinderPair(raw["example_id"], raw["pdb_id"], raw["split"], raw["cluster_id"],
        chains["target"], chains["binder"], tuple(raw["source_hashes"]))


def write_manifest(records, path, *, metadata):
    """Write once; never silently replace a locked split. Return content SHA256."""
    records = sorted(records, key=lambda r: r["example_id"])
    validate_splits([record_to_pair(r) for r in records],
                    {r["example_id"]: r["homology_groups"] for r in records})
    payload = dict(schema_version=1, metadata=metadata, records=records)
    document = dict(payload=payload, sha256=digest(payload))
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", encoding="utf-8") as stream:
        stream.write(canonical_json(document) + "\n")
    return document["sha256"]


def read_manifest(path):
    """Check integrity and overlap before any training or evaluation begins."""
    document = json.loads(Path(path).read_text(encoding="utf-8"))
    payload = document["payload"]
    if digest(payload) != document["sha256"] or payload["schema_version"] != 1:
        raise ValueError("Manifest checksum/schema mismatch")
    records = payload["records"]
    validate_splits([record_to_pair(r) for r in records],
                    {r["example_id"]: r["homology_groups"] for r in records})
    return document


@dataclass(frozen=True)
class Sample:
    example_id: str
    family: str
    example: InterfaceExample

    def to(self, device):
        x = self.example
        return Sample(self.example_id, self.family, InterfaceExample(x.graph.to(device),
            x.target_tokens.to(device), x.binder_tokens.to(device), x.labels.to(device), x.mask.to(device)))


class ComplexDataset(Dataset):
    """CPU-only preprocessing; no unmasked binder embedding is ever cached.

    A ragged batch preserves the tested one-complex model. The trainer performs
    sequential forwards and accumulates gradients; this is not padded parallel
    attention and is not advertised as GPU throughput optimization.
    """
    def __init__(self, manifest, split, alphabet, *, mask_seed=2026, mask_fraction=0.15, cutoff=8., geometry="ca"):
        if split not in {"train", "val", "test"} or not 0 < mask_fraction <= 1:
            raise ValueError("Valid split and masking fraction required")
        doc = read_manifest(manifest)
        self.manifest_sha = doc["sha256"]
        self.records = [r for r in doc["payload"]["records"] if r["split"] == split]
        if not self.records:
            raise ValueError(f"Empty {split} split")
        self.pairs = [record_to_pair(r) for r in self.records]
        self.examples = [prepare_interface(p, alphabet, cutoff=cutoff) for p in self.pairs]
        if geometry not in {"ca", "frames"}:
            raise ValueError("Unknown geometry")
        self.geometry = geometry
        if geometry == "frames":
            from ..geometry import with_local_frames
            self.examples = [replace(x, graph=with_local_frames(x.graph, p.target, p.binder))
                             for x, p in zip(self.examples, self.pairs)]
        self.alphabet, self.mask_seed, self.mask_fraction = alphabet, mask_seed, mask_fraction
        self.epoch = 0

    def __len__(self):
        return len(self.records)

    def __getitem__(self, index):
        r, x = self.records[index], self.examples[index]
        seed = int(digest([self.mask_seed, self.epoch, r["example_id"]])[:16], 16) % (2**63)
        candidates = x.mask.nonzero().flatten()
        permutation = torch.randperm(len(candidates), generator=torch.Generator().manual_seed(seed))
        chosen = candidates[permutation[:max(1, math.ceil(len(candidates)*self.mask_fraction))]]
        mask = torch.zeros_like(x.mask)
        mask[chosen] = True
        example = InterfaceExample(x.graph, x.target_tokens,
            mask_residues(x.labels, mask, self.alphabet.mask_idx), x.labels, mask)
        return Sample(r["example_id"], r["homology_groups"][0], example)


def ragged_collate(samples):
    """No padding or cross-complex edges; each list element stays independent."""
    return samples


def make_loader(dataset, batch_size=2, *, shuffle=False, seed=7):
    if batch_size < 1:
        raise ValueError("batch_size must be positive")
    return DataLoader(dataset, batch_size=batch_size, shuffle=shuffle, num_workers=0,
                      collate_fn=ragged_collate, generator=torch.Generator().manual_seed(seed))
