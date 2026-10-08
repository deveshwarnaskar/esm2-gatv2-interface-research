"""V14 triadic registration-purified amino-acid logit adapter."""
from __future__ import annotations
from dataclasses import dataclass
import torch
from torch import Tensor, nn
from torch.nn import functional as F
from .graph import InterfaceGraph

CANONICAL_AAS = "ACDEFGHIKLMNPQRSTVWY"

@dataclass(frozen=True)
class TriadicLogitOutput:
    logits: Tensor
    residual20: Tensor
    neighbor_mask: Tensor

def center_axis(x: Tensor, axis: int) -> Tensor:
    return x - x.mean(dim=axis, keepdim=True)

def three_way_center(scores: Tensor) -> Tensor:
    if scores.ndim != 3:
        raise ValueError("scores must have shape [A,M,M]")
    if scores.shape[1] != scores.shape[2]:
        raise ValueError("target/geometry axes must have equal size")
    return center_axis(center_axis(center_axis(scores, 0), 1), 2)

class TriadicRegistrationLogitAdapter(nn.Module):
    def __init__(self, dim: int, edge_dim: int = 16, hidden_dim: int = 86):
        super().__init__()
        if min(dim, edge_dim, hidden_dim) <= 0:
            raise ValueError("all dimensions must be positive")
        self.dim = dim
        self.edge_dim = edge_dim
        self.hidden_dim = hidden_dim
        self.query = nn.Linear(dim, hidden_dim, bias=False)
        self.candidate = nn.Linear(dim, hidden_dim, bias=False)
        self.target = nn.Linear(dim, hidden_dim, bias=False)
        self.edge = nn.Linear(edge_dim, hidden_dim, bias=False)
        self.output = nn.Linear(hidden_dim, 1, bias=False)
        self.gate = nn.Parameter(torch.zeros(()))

    def _score_tensor(self, binder_row: Tensor, aa_states: Tensor,
                      target_states: Tensor, edge_states: Tensor) -> Tensor:
        if binder_row.shape != (1, self.dim):
            raise ValueError("binder_row must have shape [1,dim]")
        if aa_states.shape != (20, self.dim):
            raise ValueError("aa_states must have shape [20,dim]")
        if target_states.ndim != 2 or target_states.shape[1] != self.dim:
            raise ValueError("target_states must have shape [M,dim]")
        if edge_states.shape != (target_states.shape[0], self.edge_dim):
            raise ValueError("edge_states must have shape [M,edge_dim]")
        q = self.query(binder_row)[0]
        a = self.candidate(aa_states)[:, None, None, :]
        t = self.target(target_states)[None, :, None, :]
        g = self.edge(edge_states.to(target_states.dtype))[None, None, :, :]
        joint = a + t + g + q[None, None, None, :]
        return self.output(F.silu(joint)).squeeze(-1)

    def residual20(self, binder: Tensor, target: Tensor,
                   aa_states: Tensor, graph: InterfaceGraph):
        graph.validate()
        if binder.shape != (graph.n_binder, self.dim):
            raise ValueError("binder shape does not match graph/model")
        if target.shape != (graph.n_target, self.dim):
            raise ValueError("target shape does not match graph/model")
        if graph.edge_features.shape[1] != self.edge_dim:
            raise ValueError("edge feature width does not match adapter")
        src, dst = graph.edge_index
        rows = []
        mask = torch.zeros(graph.n_binder, dtype=torch.bool, device=binder.device)
        scale = self.gate.tanh()
        for i in range(graph.n_binder):
            incoming = torch.where(dst == i)[0]
            if incoming.numel() < 2:
                evidence = binder.new_zeros(20)
            else:
                mask[i] = True
                scores = self._score_tensor(
                    binder[i:i + 1], aa_states, target[src[incoming]],
                    graph.edge_features[incoming]
                )
                pure = three_way_center(scores)
                idx = torch.arange(incoming.numel(), device=binder.device)
                evidence = pure[:, idx, idx].mean(dim=1)
                evidence = evidence - evidence.mean()
            rows.append(scale * evidence)
        return torch.stack(rows), mask

    def forward(self, base_logits: Tensor, binder: Tensor, target: Tensor,
                aa_states: Tensor, canonical_token_indices: Tensor,
                graph: InterfaceGraph) -> TriadicLogitOutput:
        if base_logits.ndim != 3 or base_logits.shape[0] != 1:
            raise ValueError("base_logits must have shape [1,N+2,V]")
        if canonical_token_indices.shape != (20,):
            raise ValueError("canonical_token_indices must have shape [20]")
        residual, mask = self.residual20(binder, target, aa_states, graph)
        logits = base_logits.clone()
        residue_logits = logits[0, 1:-1]
        residue_logits[:, canonical_token_indices] = residue_logits[:, canonical_token_indices] + residual
        logits[0, 1:-1] = residue_logits
        return TriadicLogitOutput(logits=logits, residual20=residual, neighbor_mask=mask)

class TriadicLogitESM(nn.Module):
    def __init__(self, backbone: nn.Module,
                 adapter: TriadicRegistrationLogitAdapter,
                 repr_layer: int = 3):
        super().__init__()
        if not 1 <= repr_layer <= backbone.num_layers:
            raise ValueError("repr_layer out of range")
        if adapter.query.in_features != backbone.embed_dim:
            raise ValueError("adapter width must equal ESM hidden width")
        self.backbone = backbone.requires_grad_(False).eval()
        self.adapter = adapter
        self.repr_layer = repr_layer
        ids = [backbone.alphabet.get_idx(a) for a in CANONICAL_AAS]
        self.register_buffer("canonical_token_indices", torch.tensor(ids, dtype=torch.long))

    def train(self, mode: bool = True):
        super().train(mode)
        self.backbone.eval()
        return self

    def forward_diagnostics(self, binder_tokens: Tensor,
                            target_tokens: Tensor,
                            graph: InterfaceGraph) -> TriadicLogitOutput:
        graph.validate()
        with torch.no_grad():
            target_out = self.backbone(target_tokens, repr_layers=[self.repr_layer])
            binder_out = self.backbone(binder_tokens, repr_layers=[self.repr_layer])
            target = target_out["representations"][self.repr_layer][0, 1:-1]
            binder = binder_out["representations"][self.repr_layer][0, 1:-1]
            base_logits = binder_out["logits"]
            aa_states = self.backbone.embed_tokens(self.canonical_token_indices)
        return self.adapter(base_logits, binder, target, aa_states,
                            self.canonical_token_indices, graph)

    def forward(self, binder_tokens: Tensor, target_tokens: Tensor,
                graph: InterfaceGraph) -> Tensor:
        return self.forward_diagnostics(binder_tokens, target_tokens, graph).logits
