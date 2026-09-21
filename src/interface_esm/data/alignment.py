"""PURPOSE: Keep sequence, author residue IDs and backbone atoms in one order.
INPUT: A local PDB/mmCIF chain; optional full sequence AND explicit residue IDs.
OUTPUT: AlignedChain with sequence, IDs, coordinates and atom-validity mask.
SHAPES: backbone [L,3,3], atom_mask [L,3]; atom order N, CA, C.
MATH: Sequence position i corresponds to token i+1 (BOS occupies token zero).
Missing atoms have zero storage and false validity, never invented coordinates.
PREREQUISITES: PDB insertion codes, missing residues, boolean indexing, dataclasses.
REFERENCES: Bio.PDB https://biopython.org/docs/latest/Tutorial/chapter_pdb.html
PINDER residue mappings: https://github.com/pinder-org/pinder
ESM token conventions: https://github.com/facebookresearch/esm/blob/main/esm/data.py
"""
from dataclasses import dataclass
from pathlib import Path
import gzip
import torch

AA = "ACDEFGHIKLMNPQRSTVWY"

@dataclass(frozen=True)
class AlignedChain:
    sequence: str
    residue_ids: tuple[tuple[int, str], ...]
    backbone: torch.Tensor
    atom_mask: torch.Tensor
    sequence_scope: str = "observed_polymer"

    def validate(self):
        """Reject ambiguous mappings before they become incorrect training labels."""
        n = len(self.sequence)
        if not n or any(a not in AA for a in self.sequence):
            raise ValueError("Nonempty canonical sequence required")
        if len(self.residue_ids) != n or len(set(self.residue_ids)) != n:
            raise ValueError("Residue IDs must be unique and sequence-aligned")
        if self.backbone.shape != (n, 3, 3) or not self.backbone.is_floating_point():
            raise ValueError("Backbone must be floating [L,3,3]")
        if self.atom_mask.shape != (n, 3) or self.atom_mask.dtype != torch.bool:
            raise ValueError("Atom mask must be boolean [L,3]")
        if self.atom_mask.device != self.backbone.device or not torch.isfinite(self.backbone).all():
            raise ValueError("Finite coordinates and matching devices required")


def read_chain(path, chain_id, *, sequence=None, residue_ids=None):
    """Parse one model strictly, preserving insertion codes and missing atoms.

    Without an external mapping, sequence_scope is observed_polymer: this does
    NOT reconstruct unresolved SEQRES residues or claim full biological sequence.
    For full sequences supply one author (number, insertion-code) per position;
    absent residues retain their sequence position with all atom masks false.
    Alignment is never guessed from residue numbers or an ambiguous homopolymer.
    Alternative conformations must be resolved by upstream curation.
    """
    from Bio.PDB import PDBParser, MMCIFParser
    from Bio.Data.PDBData import protein_letters_3to1
    path = Path(path)
    suffix = path.with_suffix("").suffix if path.suffix == ".gz" else path.suffix
    parser = MMCIFParser(QUIET=True) if suffix in {".cif", ".mmcif"} else PDBParser(QUIET=True, PERMISSIVE=False)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        models = list(parser.get_structure("input", handle).get_models())
    if len(models) != 1 or chain_id not in models[0]:
        raise ValueError("Exactly one model and the requested chain required")
    residues = {}
    for res in models[0][chain_id]:
        if res.id[0] != " ":
            continue  # water/cofactors are outside this protein-only representation
        if res.is_disordered() or res.resname not in protein_letters_3to1:
            raise ValueError("Resolve noncanonical/disordered polymer residues first")
        key = (res.id[1], res.id[2].strip())
        residues[key] = res
    if (sequence is None) != (residue_ids is None):
        raise ValueError("Supply both sequence and residue_ids, or neither")
    scope = "explicit_full_sequence" if sequence is not None else "observed_polymer"
    if sequence is None:
        residue_ids = tuple(residues)
        sequence = "".join(protein_letters_3to1[r.resname] for r in residues.values())
    residue_ids = tuple(residue_ids)
    if len(residue_ids) != len(sequence) or len(set(residue_ids)) != len(residue_ids):
        raise ValueError("Invalid explicit residue mapping")
    if set(residues) - set(residue_ids):
        raise ValueError("Explicit mapping omits observed polymer residues")
    xyz = torch.zeros(len(sequence), 3, 3)
    valid = torch.zeros(len(sequence), 3, dtype=torch.bool)
    for i, key in enumerate(residue_ids):
        res = residues.get(key)
        if res is None:
            continue
        if protein_letters_3to1[res.resname] != sequence[i]:
            raise ValueError("Sequence/structure residue mismatch")
        for j, atom in enumerate(("N", "CA", "C")):
            if atom in res:
                xyz[i, j] = torch.tensor(res[atom].coord.copy())
                valid[i, j] = True
    result = AlignedChain(sequence, residue_ids, xyz, valid, scope)
    result.validate()
    return result
