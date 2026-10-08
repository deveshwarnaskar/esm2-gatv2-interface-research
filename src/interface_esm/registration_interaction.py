"""Registration-centered target/geometry interaction adapter.

This is an experimental architecture candidate, not a novelty claim.

For each receiving binder residue, the observed interface supplies aligned pairs
(target hidden state, edge geometry).  We evaluate one shared nonlinear pair
function on the full cross product of the observed target-state multiset and the
observed geometry-slot multiset, double-center that pair matrix, then aggregate
only the observed registration (its diagonal after joint edge ordering).

The double centering removes every target-only, geometry-only, and constant main
effect from this branch exactly.  It is also an O(m^2) exact implementation of
"observed registration minus the expectation over every target-feature
permutation across the fixed geometry slots" for a neighbourhood of size m.
Double centering / functional-ANOVA interaction purification is established
mathematics; the research question is whether this particular internal
protein-interface composition is useful and sufficiently distinct from prior
protein-design architectures.
"""

from __future__ import annotations

from dataclasses import dataclass

import torch
from torch import Tensor, nn
from torch.nn import functional as F

from .graph import InterfaceGraph


@dataclass(frozen=True)
class RegistrationInteractionOutput:
    """Binder states plus the explicit registration-sensitive residual."""

    hidden: Tensor
    residual: Tensor
    neighbor_mask: Tensor


def double_center_pair_matrix(pair: Tensor) -> Tensor:
    """Remove row and column main effects from ``[..., M, M, D]``.

    The two matrix axes are the target-feature choice and geometry-slot choice.
    For a matrix-valued pair function ``P[j,k]`` the returned tensor is

    ``P - mean_k(P) - mean_j(P) + mean_{j,k}(P)``.

    This is a standard two-way interaction centering operation; it is included
    explicitly so its algebraic role stays auditable.
    """
    if pair.ndim < 3:
        raise ValueError("pair must have at least two matrix axes and one feature axis")
    if pair.shape[-3] != pair.shape[-2]:
        raise ValueError("pair matrix axes must be square")
    row_mean = pair.mean(dim=-2, keepdim=True)
    col_mean = pair.mean(dim=-3, keepdim=True)
    grand_mean = pair.mean(dim=(-3, -2), keepdim=True)
    return pair - row_mean - col_mean + grand_mean


def observed_minus_permutation_mean(pair: Tensor) -> Tensor:
    """Exact registration contrast from a pair-message matrix.

    ``pair`` has shape ``[M,M,D]``.  Row j indexes a target hidden state and
    column k indexes a fixed geometry slot.  The observed registration is the
    diagonal.  Averaging the diagonal sum over all M! row permutations uses
    every matrix cell with weight 1/M, so the exact contrast is computable in
    O(M^2) without enumerating permutations.

    The returned vector uses a mean over observed slots; this only rescales the
    corresponding summed contrast by 1/M.
    """
    if pair.ndim != 3 or pair.shape[0] != pair.shape[1]:
        raise ValueError("pair must have shape [M,M,D]")
    m = pair.shape[0]
    if m < 1:
        raise ValueError("pair matrix must be nonempty")
    idx = torch.arange(m, device=pair.device)
    observed = pair[idx, idx].mean(dim=0)
    permutation_mean = pair.mean(dim=(0, 1))
    return observed - permutation_mean


class RegistrationInteractionAdapter(nn.Module):
    """Inject only target-feature x interface-geometry registration interaction.

    The adapter is deliberately *not* an ordinary target-conditioned GAT head.
    For each binder residue with M incoming target-interface edges, it builds an
    M x M matrix by crossing the M observed target hidden states with the M
    observed geometry slots under shared parameters.  Row/column main effects
    are removed exactly and only the observed diagonal registration is pooled.

    Consequences by construction:

    * empty or one-edge neighbourhoods receive zero correction;
    * any pair function that is target-only + geometry-only (+ constant) is
      annihilated by double centering;
    * reordering the input edges jointly reorders matrix rows/columns and cannot
      change the pooled diagonal interaction;
    * the scalar residual gate starts at zero, exactly preserving binder states.

    The O(M^2) cross product is intentional for the research reference path.
    Vectorized/blocked implementations are an optimization, not a scientific
    change.
    """

    def __init__(self, dim: int, edge_dim: int = 16, hidden_dim: int = 64):
        super().__init__()
        if min(dim, edge_dim, hidden_dim) <= 0:
            raise ValueError("all dimensions must be positive")
        self.dim = dim
        self.edge_dim = edge_dim
        self.hidden_dim = hidden_dim
        self.query = nn.Linear(dim, hidden_dim, bias=False)
        self.key = nn.Linear(dim, hidden_dim, bias=False)
        self.edge = nn.Linear(edge_dim, hidden_dim, bias=False)
        self.output = nn.Linear(hidden_dim, dim, bias=False)
        self.gate = nn.Parameter(torch.zeros(()))

    def _pair_messages(self, binder_row: Tensor, targets: Tensor, edges: Tensor) -> Tensor:
        """Return shared nonlinear messages for every target x geometry pairing."""
        if binder_row.shape != (1, self.dim):
            raise ValueError("binder_row must have shape [1, dim]")
        if targets.ndim != 2 or targets.shape[1] != self.dim:
            raise ValueError("targets must have shape [M, dim]")
        if edges.ndim != 2 or edges.shape != (targets.shape[0], self.edge_dim):
            raise ValueError("edges must have shape [M, edge_dim]")
        q = self.query(binder_row)[0]
        k = self.key(targets)
        e = self.edge(edges.to(targets.dtype))
        joint = q[None, None, :] + k[:, None, :] + e[None, :, :]
        return self.output(F.silu(joint))

    def forward_diagnostics(self, binder: Tensor, target: Tensor,
                            graph: InterfaceGraph) -> RegistrationInteractionOutput:
        """Return hidden states together with the explicit residual diagnostics."""
        graph.validate()
        if binder.shape != (graph.n_binder, self.dim):
            raise ValueError("binder state shape does not match graph/model")
        if target.shape != (graph.n_target, self.dim):
            raise ValueError("target state shape does not match graph/model")
        if graph.edge_features.shape[1] != self.edge_dim:
            raise ValueError("edge feature width does not match adapter")
        if not (binder.device == target.device == graph.edge_features.device):
            raise ValueError("states and graph must share a device")

        src, dst = graph.edge_index
        rows = []
        residual_rows = []
        neighbor_mask = torch.zeros(
            graph.n_binder, dtype=torch.bool, device=binder.device
        )
        scale = self.gate.tanh()

        for i in range(graph.n_binder):
            incoming = torch.where(dst == i)[0]
            # With fewer than two slots there is no registration degree of
            # freedom, so the scientifically defined interaction is exactly 0.
            if incoming.numel() < 2:
                residual = binder.new_zeros(self.dim)
            else:
                neighbor_mask[i] = True
                local_targets = target[src[incoming]]
                local_edges = graph.edge_features[incoming]
                pair = self._pair_messages(
                    binder[i:i + 1], local_targets, local_edges
                )
                centered = double_center_pair_matrix(pair)
                idx = torch.arange(incoming.numel(), device=binder.device)
                interaction = centered[idx, idx].mean(dim=0)
                residual = scale * interaction
            residual_rows.append(residual)
            rows.append(binder[i] + residual)

        return RegistrationInteractionOutput(
            hidden=torch.stack(rows),
            residual=torch.stack(residual_rows),
            neighbor_mask=neighbor_mask,
        )

    def forward(self, binder: Tensor, target: Tensor, graph: InterfaceGraph) -> Tensor:
        """Return binder states with the same adapter API as ``CrossInterfaceAdapter``."""
        return self.forward_diagnostics(binder, target, graph).hidden
