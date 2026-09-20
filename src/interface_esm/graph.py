"""Convert aligned residue coordinates into invariant, directed graph inputs.

Prerequisites: tensor indexing, Euclidean distance, directed graphs and radial
basis functions (RBFs). Read THEORY.md before the functions below. RBF distance
features are established practice, not a new contribution; see ProteinMPNN:
https://github.com/dauparas/ProteinMPNN/blob/main/protein_mpnn_utils.py

Indices here are zero-based RESIDUE indices, never ESM token indices or PDB
residue numbers. The model adds the BOS offset only at the model boundary.
"""

from dataclasses import dataclass
import math
import torch
from torch import Tensor


@dataclass(frozen=True)
class InterfaceGraph:
    """Sparse target -> binder edges for ONE complex, with no padding.

    edge_index[0] selects source target residues; edge_index[1] selects receiving
    binder residues. edge_features has shape [E, R]. Empty graphs are legitimate:
    a binder moved away from its target must receive exactly zero graph update.
    Coordinate-to-sequence alignment is the caller's responsibility.
    """

    edge_index: Tensor
    edge_features: Tensor
    n_target: int
    n_binder: int

    def validate(self) -> None:
        """Reject malformed graphs rather than silently connecting wrong residues."""
        if self.n_target < 1 or self.n_binder < 1:
            raise ValueError("Both chains must contain at least one residue")
        if self.edge_index.dtype != torch.long or self.edge_index.ndim != 2:
            raise ValueError("edge_index must be a long tensor [2, E]")
        if self.edge_index.shape[0] != 2:
            raise ValueError("edge_index must have two rows: target, binder")
        if self.edge_features.ndim != 2 or self.edge_features.shape[0] != self.edge_index.shape[1]:
            raise ValueError("edge_features must be [E, R]")
        if not self.edge_features.is_floating_point() or not torch.isfinite(self.edge_features).all():
            raise ValueError("edge features must be finite floating-point numbers")
        if self.edge_index.device != self.edge_features.device:
            raise ValueError("Graph tensors must share a device")
        for indices, length in zip(self.edge_index, (self.n_target, self.n_binder)):
            if indices.numel() and (indices.min() < 0 or indices.max() >= length):
                raise ValueError("Graph residue index is out of bounds")
        if torch.unique(self.edge_index, dim=1).shape[1] != self.edge_index.shape[1]:
            raise ValueError("Duplicate edges would distort attention weights")

    def to(self, device: torch.device | str) -> "InterfaceGraph":
        """Move graph tensors alongside the model; keep integer indices integer."""
        return InterfaceGraph(self.edge_index.to(device), self.edge_features.to(device),
                              self.n_target, self.n_binder)


def build_interface_graph(target_ca: Tensor, binder_ca: Tensor,
                          cutoff: float = 8.0, n_rbf: int = 16) -> InterfaceGraph:
    """Build C-alpha proximity edges in Angstroms, with Gaussian distance RBFs.

    Inputs [N_target, 3] and [N_binder, 3] must be in the SAME coordinate frame.
    Every pair with distance <= cutoff is included; there are no synthetic
    sequence edges or nearest-neighbor fallbacks. A common rotation/translation
    preserves distances, so it preserves features and predictions (up to roundoff
    and cutoff-boundary ties). Rotating only the binder changes the interface.

    This minimal distance-only representation cannot distinguish mirror images,
    side-chain orientation or all local backbone arrangements. It is an invariant
    starting point, not a complete representation of interface chemistry.
    Construction uses O(N_target*N_binder) memory; spatial indexing is future work.
    """
    if not math.isfinite(cutoff) or cutoff <= 0 or n_rbf < 2:
        raise ValueError("cutoff must be positive and n_rbf must be >= 2")
    for xyz in (target_ca, binder_ca):
        if xyz.ndim != 2 or xyz.shape[1] != 3 or xyz.shape[0] < 1:
            raise ValueError("Coordinates must have shape [N>=1, 3]")
        if not xyz.is_floating_point() or not torch.isfinite(xyz).all():
            raise ValueError("Coordinates must be finite floats; filter missing atoms first")
    if target_ca.device != binder_ca.device or target_ca.dtype != binder_ca.dtype:
        raise ValueError("Coordinate dtype and device must agree")
    distances = torch.cdist(target_ca, binder_ca)
    sources, receivers = torch.where(distances <= cutoff)
    centers = torch.linspace(0, cutoff, n_rbf, device=distances.device, dtype=distances.dtype)
    width = cutoff / (n_rbf - 1)
    features = torch.exp(-((distances[sources, receivers, None] - centers) / width).square())
    graph = InterfaceGraph(torch.stack((sources, receivers)), features,
                           len(target_ca), len(binder_ca))
    graph.validate()
    return graph
