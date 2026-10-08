"""V16 registration-evidence gated residual adapter.

The ordinary GATv2 message path is retained intact. A second scalar residual gate
is modulated by a normalized interaction statistic computed from the complete
local target-feature x geometry compatibility matrix. ``mode='constant'`` is the
parameter-identical attribution control: it replaces the sample-specific evidence
multiplier by one while keeping every trainable tensor unchanged.
"""
from __future__ import annotations

import torch
from torch import Tensor, nn
from torch.nn import functional as F

from .graph import InterfaceGraph
from .interaction_purified_attention import double_center_scores


class RegistrationEvidenceGatedAdapter(nn.Module):
    """Ordinary GATv2 message plus separately gated registration evidence path."""

    def __init__(
        self,
        dim: int,
        edge_dim: int = 16,
        hidden_dim: int = 64,
        mode: str = "evidence",
        evidence_eps: float = 1e-8,
    ):
        super().__init__()
        if mode not in {"evidence", "constant"}:
            raise ValueError("mode must be evidence or constant")
        if evidence_eps <= 0:
            raise ValueError("evidence_eps must be positive")
        self.mode = mode
        self.evidence_eps = float(evidence_eps)
        self.query = nn.Linear(dim, hidden_dim, bias=False)
        self.key = nn.Linear(dim, hidden_dim, bias=False)
        self.edge = nn.Linear(edge_dim, hidden_dim, bias=False)
        self.score = nn.Linear(hidden_dim, 1, bias=False)
        self.value = nn.Linear(dim, hidden_dim, bias=False)
        self.edge_value = nn.Linear(edge_dim, hidden_dim, bias=False)
        self.output = nn.Linear(hidden_dim, dim, bias=False)
        self.base_gate = nn.Parameter(torch.zeros(()))
        self.evidence_gate = nn.Parameter(torch.zeros(()))

    def _score_matrix(
        self,
        binder_row: Tensor,
        target_rows: Tensor,
        edge_rows: Tensor,
    ) -> Tensor:
        """All target-feature x geometry-slot GATv2 compatibility scores."""
        m = target_rows.shape[0]
        if m == 0:
            return binder_row.new_empty((0, 0))
        q = self.query(binder_row)[0]
        k = self.key(target_rows)
        g = self.edge(edge_rows.to(target_rows.dtype))
        joint = q[None, None, :] + k[:, None, :] + g[None, :, :]
        return self.score(F.leaky_relu(joint, negative_slope=0.2)).squeeze(-1)

    def _evidence_from_matrix(self, matrix: Tensor) -> Tensor:
        """Bounded observed-assignment interaction evidence in [-1,1]."""
        if matrix.shape[0] < 2:
            return matrix.new_zeros(())
        centered = double_center_scores(matrix)
        observed = centered.diagonal().mean()
        rms = (centered.square().mean() + self.evidence_eps).sqrt()
        return (observed / rms).tanh()

    def registration_evidence(
        self,
        binder: Tensor,
        target: Tensor,
        graph: InterfaceGraph,
    ) -> Tensor:
        """Return one evidence scalar per receiving binder residue."""
        graph.validate()
        src, dst = graph.edge_index
        edges = graph.edge_features.to(binder.dtype)
        values = []
        for i in range(graph.n_binder):
            incoming = torch.where(dst == i)[0]
            if incoming.numel() < 2:
                values.append(binder.new_zeros(()))
                continue
            matrix = self._score_matrix(
                binder[i : i + 1], target[src[incoming]], edges[incoming]
            )
            values.append(self._evidence_from_matrix(matrix))
        return torch.stack(values)

    def forward(self, binder: Tensor, target: Tensor, graph: InterfaceGraph) -> Tensor:
        graph.validate()
        if binder.shape != (graph.n_binder, self.query.in_features):
            raise ValueError("Binder state shape does not match graph/model")
        if target.shape != (graph.n_target, self.key.in_features):
            raise ValueError("Target state shape does not match graph/model")
        if graph.edge_features.shape[1] != self.edge.in_features:
            raise ValueError("RBF dimension does not match adapter")
        if graph.edge_features.device != binder.device or target.device != binder.device:
            raise ValueError("States and graph must be on the same device")

        src, dst = graph.edge_index
        edges = graph.edge_features.to(binder.dtype)
        messages = []
        rhos = []
        for i in range(graph.n_binder):
            incoming = torch.where(dst == i)[0]
            if incoming.numel() == 0:
                messages.append(binder.new_zeros(self.value.out_features))
                rhos.append(binder.new_zeros(()))
                continue

            source_rows = target[src[incoming]]
            edge_rows = edges[incoming]
            matrix = self._score_matrix(binder[i : i + 1], source_rows, edge_rows)
            idx = torch.arange(incoming.numel(), device=binder.device)
            raw_scores = matrix[idx, idx]
            weights = raw_scores.softmax(dim=0)
            ordinary_values = self.value(source_rows) + self.edge_value(edge_rows)
            messages.append((weights[:, None] * ordinary_values).sum(dim=0))
            rhos.append(self._evidence_from_matrix(matrix))

        delta = self.output(torch.stack(messages))
        rho = torch.stack(rhos)
        multiplier = rho if self.mode == "evidence" else torch.ones_like(rho)
        gain = self.base_gate.tanh() + self.evidence_gate.tanh() * multiplier
        return binder + gain[:, None] * delta
