"""Evidence-conditioned interface adapter (V52).

Mutation evidence affects GATv2 attention AND edge values through actual contacts.
Counterfactual native GATv2 messages are subtracted before a bounded residual.
No direct response-to-ESM shortcut; no target-label-derived reliability allowed.
This is a software hypothesis and not a biologically validated model.
"""
from __future__ import annotations
from dataclasses import dataclass
import torch
from torch import Tensor, nn
from torch.nn import functional as F
from .graph import InterfaceGraph
from .v49_internal_adapter import V49InternalGATv2, V49ResponsePanel

@dataclass(frozen=True)
class EvidenceResponsePanel(V49ResponsePanel):
    reliability: Tensor  # [Nb] externally source-only estimated, [0,1]

    def validate(self, n: int) -> None:
        super().validate(n)
        if (self.reliability.shape != (n,) or
            not self.reliability.is_floating_point() or
            not torch.isfinite(self.reliability).all() or
            torch.any(self.reliability < 0) or
            torch.any(self.reliability > 1) or
            self.reliability.device != self.scores.device):
            raise ValueError("reliability must be finite [Nb] in [0,1] on same device")

    def to(self, device: str | torch.device) -> "EvidenceResponsePanel":
        return EvidenceResponsePanel(self.scores.to(device), self.available.to(device),
                                     self.reliability.to(device))

class EvidenceConditionedGATv2(V49InternalGATv2):
    """Response-conditioned contact-specific messages without a direct bypass.

    Joint edge feature is mutation memory times a bounded target-and-geometry
    representation. An explicit native-message subtraction isolates the
    response-dependent component from the old GATv2 baseline.
    """
    def __init__(self, dim: int, edge_dim: int = 16, hidden_dim: int = 64):
        super().__init__(dim, edge_dim=edge_dim, hidden_dim=hidden_dim)
        self.contact_evidence = nn.Linear(hidden_dim, hidden_dim, bias=False)
        self.evidence_residual_gate = nn.Parameter(torch.zeros(()))

    def forward(self, binder: Tensor, target: Tensor, graph: InterfaceGraph,
                response: EvidenceResponsePanel | None = None) -> Tensor:
        if response is None:
            return super(V49InternalGATv2, self).forward(binder, target, graph)
        if not isinstance(response, EvidenceResponsePanel):
            raise TypeError("V52 requires EvidenceResponsePanel with reliability")
        graph.validate()
        response.validate(graph.n_binder)
        if binder.shape != (graph.n_binder, self.query.in_features):
            raise ValueError("binder shape mismatch")
        if target.shape != (graph.n_target, self.key.in_features):
            raise ValueError("target shape mismatch")
        if graph.edge_features.shape[1] != self.edge.in_features:
            raise ValueError("edge dimension mismatch")
        for t in (target, graph.edge_index, graph.edge_features,
                  response.scores, response.reliability):
            if t.device != binder.device:
                raise ValueError("all tensors must share device")

        memory, has_data = self._embed(response)
        memory = memory.to(dtype=binder.dtype)
        reliability = response.reliability.to(binder.dtype)*has_data.squeeze(-1)
        src, dst = graph.edge_index
        edge = graph.edge_features.to(binder.dtype)
        qb = self.query(binder)[dst]
        kt = self.key(target)[src]
        eg = self.edge(edge)
        native_joint = qb+kt+eg
        native_logits = self.score(F.leaky_relu(native_joint, negative_slope=.2)).squeeze(-1)
        native_values = self.value(target)[src]+self.edge_value(edge)

        coupling = memory[dst]*torch.tanh(kt+eg)*reliability[dst,None]
        logits = self.score(F.leaky_relu(native_joint+coupling, negative_slope=.2)).squeeze(-1)
        values = native_values+self.contact_evidence(coupling)

        native_messages = []
        conditioned_messages = []
        for i in range(graph.n_binder):
            active = dst == i
            if active.any():
                old = native_logits[active].softmax(0)
                new = logits[active].softmax(0)
                native_messages.append((old[:,None]*native_values[active]).sum(0))
                conditioned_messages.append((new[:,None]*values[active]).sum(0))
            else:
                native_messages.append(binder.new_zeros(self.value.out_features))
                conditioned_messages.append(binder.new_zeros(self.value.out_features))
        native_delta = self.output(torch.stack(native_messages))
        conditioned_delta = self.output(torch.stack(conditioned_messages))
        return (binder + torch.tanh(self.gate)*native_delta
                + torch.tanh(self.evidence_residual_gate)*reliability[:,None]*
                  (conditioned_delta-native_delta))
