"""V15 interaction-purified registration attention.

The ordinary target/geometry VALUE path is retained. Only attention routing is
purified by removing target-only and geometry-only main effects from the full
local target-feature x geometry compatibility matrix. mode='raw' is a
parameter-identical ordinary GATv2 attribution control.
"""
from __future__ import annotations

import torch
from torch import Tensor, nn
from torch.nn import functional as F

from .graph import InterfaceGraph


def double_center_scores(scores: Tensor) -> Tensor:
    """Remove row and column main effects from a square score matrix."""
    if scores.ndim != 2 or scores.shape[0] != scores.shape[1]:
        raise ValueError("scores must be square [M,M]")
    return (
        scores
        - scores.mean(dim=1, keepdim=True)
        - scores.mean(dim=0, keepdim=True)
        + scores.mean()
    )


class InteractionPurifiedAttentionAdapter(nn.Module):
    """Cross-interface adapter with raw or interaction-purified attention."""

    def __init__(
        self,
        dim: int,
        edge_dim: int = 16,
        hidden_dim: int = 64,
        mode: str = "interaction_centered",
    ):
        super().__init__()
        if mode not in {"raw", "interaction_centered"}:
            raise ValueError("mode must be raw or interaction_centered")
        self.mode = mode
        self.query = nn.Linear(dim, hidden_dim, bias=False)
        self.key = nn.Linear(dim, hidden_dim, bias=False)
        self.edge = nn.Linear(edge_dim, hidden_dim, bias=False)
        self.score = nn.Linear(hidden_dim, 1, bias=False)
        self.value = nn.Linear(dim, hidden_dim, bias=False)
        self.edge_value = nn.Linear(edge_dim, hidden_dim, bias=False)
        self.output = nn.Linear(hidden_dim, dim, bias=False)
        self.gate = nn.Parameter(torch.zeros(()))

    def _routing_scores(
        self,
        binder_row: Tensor,
        target_rows: Tensor,
        edge_rows: Tensor,
    ) -> Tensor:
        """Return one observed routing score per incoming edge."""
        m = target_rows.shape[0]
        if m == 0:
            return binder_row.new_empty((0,))
        q = self.query(binder_row)[0]
        k = self.key(target_rows)
        g = self.edge(edge_rows.to(target_rows.dtype))
        joint = q[None, None, :] + k[:, None, :] + g[None, :, :]
        matrix = self.score(F.leaky_relu(joint, negative_slope=0.2)).squeeze(-1)
        if self.mode == "interaction_centered":
            matrix = double_center_scores(matrix)
        idx = torch.arange(m, device=matrix.device)
        return matrix[idx, idx]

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
        for i in range(graph.n_binder):
            incoming = torch.where(dst == i)[0]
            if incoming.numel() == 0:
                messages.append(binder.new_zeros(self.value.out_features))
                continue
            source_rows = target[src[incoming]]
            edge_rows = edges[incoming]
            scores = self._routing_scores(binder[i : i + 1], source_rows, edge_rows)
            weights = scores.softmax(dim=0)
            values = self.value(source_rows) + self.edge_value(edge_rows)
            messages.append((weights[:, None] * values).sum(dim=0))

        delta = self.output(torch.stack(messages))
        return binder + self.gate.tanh() * delta
