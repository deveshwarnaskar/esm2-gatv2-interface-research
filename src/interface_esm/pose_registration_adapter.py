"""Experimental geometry-registration adapter for frozen ESM-2.

Explicit architectural change versus the ordinary CrossInterfaceAdapter:
the binder update has two independently gated terms: (1) the original GATv2
message and (2) the part of that message lost when *edge features are
permuted among contacts of each receiving binder residue*. Both branches
share learned projections, so the diagnostic asks whether the geometry to
target-residue assignment is useful beyond edge-feature marginals.

This is a MATCHED REGISTRATION CONTROL, NOT a physically realistic wrong
docking pose. The target residues and graph edges are deliberately fixed.
Existing V12--V18 work contains related ideas; do not claim novelty.
"""

import torch
from torch import Tensor, nn
from torch.nn import functional as F

from .adapter import CrossInterfaceAdapter
from .graph import InterfaceGraph


def permute_edge_registration(graph: InterfaceGraph) -> InterfaceGraph:
    """Deterministic, per-binder cyclic permutation of edge-feature rows.

    Conserves topology, edge-feature multiset *per receiver*, E, and degree.
    Mutates neither the supplied graph nor its edge features.
    """
    graph.validate()
    dst = graph.edge_index[1]
    features = graph.edge_features.clone()
    for i in range(graph.n_binder):
        indices = torch.nonzero(dst == i, as_tuple=False).flatten()
        if indices.numel() > 1:
            features[indices] = graph.edge_features[indices.roll(1)]
    return InterfaceGraph(graph.edge_index.clone(), features,
                          graph.n_target, graph.n_binder)


class PoseRegistrationAdapter(CrossInterfaceAdapter):
    """GATv2 base plus separately gated observed-vs-registration-null residual.

    Starts as the exact identity. Both gates can receive first-step gradients
    when their respective signals are nonzero. Uses the SAME learned attention
    and value weights for true and permuted contacts, not separate models.
    """

    def __init__(self, dim: int, edge_dim: int = 16, hidden_dim: int = 64):
        super().__init__(dim, edge_dim=edge_dim, hidden_dim=hidden_dim, attention="gatv2")
        self.contrast_gate = nn.Parameter(torch.zeros(()))

    def _raw_message(self, binder: Tensor, target: Tensor, graph: InterfaceGraph) -> Tensor:
        graph.validate()
        if binder.shape != (graph.n_binder, self.query.in_features):
            raise ValueError("Binder shape mismatch")
        if target.shape != (graph.n_target, self.key.in_features):
            raise ValueError("Target shape mismatch")
        if graph.edge_features.shape[1] != self.edge.in_features:
            raise ValueError("Edge feature width mismatch")
        if binder.device != target.device or graph.edge_features.device != binder.device:
            raise ValueError("Tensor device mismatch")
        src, dst = graph.edge_index
        edges = graph.edge_features.to(dtype=binder.dtype)
        joint = self.query(binder)[dst] + self.key(target)[src] + self.edge(edges)
        score = self.score(F.leaky_relu(joint, 0.2)).squeeze(-1)
        values = self.value(target)[src] + self.edge_value(edges)
        messages = []
        for i in range(graph.n_binder):
            m = dst == i
            if m.any():
                weights = score[m].softmax(0)
                messages.append((weights[:, None] * values[m]).sum(dim=0))
            else:
                messages.append(binder.new_zeros(self.value.out_features))
        return self.output(torch.stack(messages))

    def forward(self, binder: Tensor, target: Tensor, graph: InterfaceGraph) -> Tensor:
        positive = self._raw_message(binder, target, graph)
        if bool(self.contrast_gate.detach().abs().item() > 0.0) or self.training:
            negative = self._raw_message(binder, target, permute_edge_registration(graph))
            contrast = positive - negative
        else:
            # Only an inference speed shortcut when contrast gate is provably 0.
            contrast = torch.zeros_like(positive)
        return binder + torch.tanh(self.gate) * positive + torch.tanh(self.contrast_gate) * contrast
