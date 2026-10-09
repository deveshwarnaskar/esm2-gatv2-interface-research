"""V18 odd nonlinear set encoder over local swap-contrast vectors."""
from __future__ import annotations

import torch
from torch import Tensor, nn
from torch.nn import functional as F

from .graph import InterfaceGraph


class OddSwapSetInterfaceAdapter(nn.Module):
    """Ordinary GATv2 base path plus a nonlinear odd swap-token residual.

    ``mode='odd_nonlinear'`` applies tanh to every encoded swap token before
    pooling. ``mode='linear_control'`` has identical parameters but pools the
    encoded tokens linearly, reproducing the V17-style collapsed statistic up
    to learned linear maps. Both modes retain the same ordinary GATv2 path.
    """

    def __init__(self, dim: int, edge_dim: int = 16, hidden_dim: int = 64,
                 contrast_dim: int = 64, mode: str = "odd_nonlinear"):
        super().__init__()
        if mode not in {"odd_nonlinear", "linear_control"}:
            raise ValueError("mode must be odd_nonlinear or linear_control")
        if min(dim, edge_dim, hidden_dim, contrast_dim) <= 0:
            raise ValueError("all dimensions must be positive")
        self.mode = mode
        self.query = nn.Linear(dim, hidden_dim, bias=False)
        self.key = nn.Linear(dim, hidden_dim, bias=False)
        self.edge = nn.Linear(edge_dim, hidden_dim, bias=False)
        self.score = nn.Linear(hidden_dim, 1, bias=False)
        self.value = nn.Linear(dim, hidden_dim, bias=False)
        self.edge_value = nn.Linear(edge_dim, hidden_dim, bias=False)
        self.output = nn.Linear(hidden_dim, dim, bias=False)
        self.contrast_encode = nn.Linear(hidden_dim, contrast_dim, bias=False)
        self.swap_output = nn.Linear(contrast_dim, dim, bias=False)
        self.base_gate = nn.Parameter(torch.zeros(()))
        self.swap_gate = nn.Parameter(torch.zeros(()))

    def _pair_tensor(self, binder_row: Tensor, target_rows: Tensor,
                     edge_rows: Tensor) -> Tensor:
        if binder_row.shape != (1, self.query.in_features):
            raise ValueError("binder_row must have shape [1,D]")
        if target_rows.ndim != 2 or target_rows.shape[1] != self.key.in_features:
            raise ValueError("target_rows must have shape [M,D]")
        if edge_rows.shape != (target_rows.shape[0], self.edge.in_features):
            raise ValueError("edge_rows must have shape [M,E]")
        q = self.query(binder_row)[0]
        k = self.key(target_rows)
        g = self.edge(edge_rows.to(target_rows.dtype))
        return F.silu(q[None, None, :] + k[:, None, :] + g[None, :, :])

    @staticmethod
    def _swap_tokens(pair_tensor: Tensor) -> Tensor:
        if pair_tensor.ndim != 3 or pair_tensor.shape[0] != pair_tensor.shape[1]:
            raise ValueError("pair_tensor must have shape [M,M,H]")
        m, _, h = pair_tensor.shape
        rows = []
        for j in range(m):
            for k in range(j + 1, m):
                rows.append(pair_tensor[j, j] + pair_tensor[k, k]
                            - pair_tensor[j, k] - pair_tensor[k, j])
        return torch.stack(rows) if rows else pair_tensor.new_zeros((0, h))

    def second_hidden(self, pair_tensor: Tensor) -> Tensor:
        tokens = self._swap_tokens(pair_tensor)
        if tokens.shape[0] == 0:
            return pair_tensor.new_zeros(self.contrast_encode.out_features)
        encoded = self.contrast_encode(tokens)
        if self.mode == "odd_nonlinear":
            encoded = torch.tanh(encoded)
        return encoded.mean(dim=0)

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
        base_messages = []
        second_messages = []
        for i in range(graph.n_binder):
            incoming = torch.where(dst == i)[0]
            if incoming.numel() == 0:
                base_messages.append(binder.new_zeros(self.value.out_features))
                second_messages.append(binder.new_zeros(self.contrast_encode.out_features))
                continue

            source_rows = target[src[incoming]]
            edge_rows = edges[incoming]
            q = self.query(binder[i:i + 1])[0]
            joint = q[None, :] + self.key(source_rows) + self.edge(edge_rows)
            scores = self.score(F.leaky_relu(joint, negative_slope=0.2)).squeeze(-1)
            weights = scores.softmax(dim=0)
            values = self.value(source_rows) + self.edge_value(edge_rows)
            base_messages.append((weights[:, None] * values).sum(dim=0))

            pair_tensor = self._pair_tensor(binder[i:i + 1], source_rows, edge_rows)
            second_messages.append(self.second_hidden(pair_tensor))

        delta_base = self.output(torch.stack(base_messages))
        delta_swap = self.swap_output(torch.stack(second_messages))
        return binder + self.base_gate.tanh() * delta_base + self.swap_gate.tanh() * delta_swap
