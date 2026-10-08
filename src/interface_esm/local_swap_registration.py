"""Candidate-level local-swap registration evidence for frozen ESM-2.

This module is an experimental research architecture, not a novelty claim.

For each binder receiver, the same target-feature multiset is crossed with the
same geometry-slot multiset. A shared pair scorer emits one score per canonical
amino-acid candidate for every feature/slot pairing. The observed assignment is
compared with the complete set of single-transposition assignments. Only this
local matched-registration log evidence is added to frozen ESM-2 logits.

Generic energy correction, log-sum-exp, contrastive negatives and frozen pLM
heads are prior art. The research question is the narrow protein-interface
composition and whether it is useful under matched controls.
"""
from __future__ import annotations

from dataclasses import dataclass

import torch
from torch import Tensor, nn
from torch.nn import functional as F

from .graph import InterfaceGraph

CANONICAL_AA = "ACDEFGHIKLMNPQRSTVWY"


@dataclass(frozen=True)
class LocalSwapDiagnostics:
    """Per-residue local-registration evidence before and after the scalar gate."""

    evidence: Tensor
    correction: Tensor
    neighbor_mask: Tensor


def local_swap_registration_scores(pair: Tensor) -> Tensor:
    """Return identity + every single-transposition assignment score.

    ``pair`` has shape ``[M,M,C]``. Row ``j`` selects target feature ``j`` and
    column ``k`` selects fixed geometry slot ``k``. The output has shape
    ``[1 + M(M-1)/2, C]`` with the observed registration first.
    """
    if pair.ndim != 3 or pair.shape[0] != pair.shape[1]:
        raise ValueError("pair must have shape [M,M,C]")
    m = pair.shape[0]
    if m < 1:
        raise ValueError("pair matrix must be nonempty")
    idx = torch.arange(m, device=pair.device)
    observed = pair[idx, idx].mean(dim=0)
    scores = [observed]
    for j in range(m):
        for k in range(j + 1, m):
            delta = (pair[j, k] + pair[k, j] - pair[j, j] - pair[k, k]) / m
            scores.append(observed + delta)
    return torch.stack(scores, dim=0)


def local_swap_log_evidence(pair: Tensor) -> Tensor:
    """Observed score minus log-mean-exp over identity + all transpositions."""
    scores = local_swap_registration_scores(pair)
    return scores[0] - torch.logsumexp(scores, dim=0) + torch.log(
        scores.new_tensor(float(scores.shape[0]))
    )


class LocalSwapRegistrationHead(nn.Module):
    """Shared candidate-aware target-feature x geometry scorer.

    ``mode='local_swap'`` applies the matched local-registration evidence.
    ``mode='actual'`` is a parameter-identical ablation that injects only the
    observed diagonal score.
    """

    def __init__(self, dim: int, edge_dim: int = 16, hidden_dim: int = 124,
                 mode: str = "local_swap"):
        super().__init__()
        if min(dim, edge_dim, hidden_dim) <= 0:
            raise ValueError("all dimensions must be positive")
        if mode not in {"local_swap", "actual"}:
            raise ValueError("mode must be local_swap or actual")
        self.dim = dim
        self.edge_dim = edge_dim
        self.hidden_dim = hidden_dim
        self.mode = mode
        self.query = nn.Linear(dim, hidden_dim, bias=False)
        self.key = nn.Linear(dim, hidden_dim, bias=False)
        self.edge = nn.Linear(edge_dim, hidden_dim, bias=False)
        self.output = nn.Linear(hidden_dim, len(CANONICAL_AA), bias=False)
        self.gate = nn.Parameter(torch.zeros(()))

    def _pair_scores(self, binder_row: Tensor, targets: Tensor, edges: Tensor) -> Tensor:
        if binder_row.shape != (1, self.dim):
            raise ValueError("binder_row must have shape [1,dim]")
        if targets.ndim != 2 or targets.shape[1] != self.dim:
            raise ValueError("targets must have shape [M,dim]")
        if edges.ndim != 2 or edges.shape != (targets.shape[0], self.edge_dim):
            raise ValueError("edges must have shape [M,edge_dim]")
        q = self.query(binder_row)[0]
        k = self.key(targets)
        e = self.edge(edges.to(targets.dtype))
        joint = q[None, None, :] + k[:, None, :] + e[None, :, :]
        return self.output(F.silu(joint))

    def forward_diagnostics(self, binder: Tensor, target: Tensor,
                            graph: InterfaceGraph) -> LocalSwapDiagnostics:
        graph.validate()
        if binder.shape != (graph.n_binder, self.dim):
            raise ValueError("binder state shape does not match graph/model")
        if target.shape != (graph.n_target, self.dim):
            raise ValueError("target state shape does not match graph/model")
        if graph.edge_features.shape[1] != self.edge_dim:
            raise ValueError("edge feature width does not match head")
        if not (binder.device == target.device == graph.edge_features.device):
            raise ValueError("states and graph must share a device")

        src, dst = graph.edge_index
        evidence_rows = []
        mask = torch.zeros(graph.n_binder, dtype=torch.bool, device=binder.device)
        for i in range(graph.n_binder):
            incoming = torch.where(dst == i)[0]
            if incoming.numel() < 2:
                value = binder.new_zeros(len(CANONICAL_AA))
            else:
                mask[i] = True
                pair = self._pair_scores(
                    binder[i:i + 1], target[src[incoming]], graph.edge_features[incoming]
                )
                if self.mode == "local_swap":
                    value = local_swap_log_evidence(pair)
                else:
                    idx = torch.arange(incoming.numel(), device=binder.device)
                    value = pair[idx, idx].mean(dim=0)
            evidence_rows.append(value)
        evidence = torch.stack(evidence_rows)
        correction = self.gate.tanh() * evidence
        return LocalSwapDiagnostics(evidence=evidence, correction=correction, neighbor_mask=mask)

    def forward(self, binder: Tensor, target: Tensor, graph: InterfaceGraph) -> Tensor:
        return self.forward_diagnostics(binder, target, graph).correction


class LocalSwapInterfaceESM(nn.Module):
    """Frozen ESM-2 plus a direct canonical-AA local-registration correction."""

    def __init__(self, backbone: nn.Module, head: LocalSwapRegistrationHead,
                 after_layer: int = 3):
        super().__init__()
        if not 1 <= after_layer <= backbone.num_layers:
            raise ValueError("after_layer must be an existing ESM layer")
        if head.dim != backbone.embed_dim:
            raise ValueError("head width must equal ESM hidden width")
        self.backbone = backbone.requires_grad_(False).eval()
        self.head = head
        self.after_layer = after_layer
        aa_indices = [backbone.alphabet.get_idx(a) for a in CANONICAL_AA]
        projection = torch.zeros(len(CANONICAL_AA), len(backbone.alphabet))
        projection[torch.arange(len(CANONICAL_AA)), torch.tensor(aa_indices)] = 1.0
        self.register_buffer("aa_projection", projection, persistent=True)

    def train(self, mode: bool = True):
        super().train(mode)
        self.backbone.eval()
        return self

    def _validate_tokens(self, tokens: Tensor, n_residues: int, allow_mask: bool) -> None:
        if tokens.dtype != torch.long or tokens.shape != (1, n_residues + 2):
            raise ValueError("Expected one unpadded chain [1,residues+2] with BOS/EOS")
        if tokens[0, 0] != self.backbone.cls_idx or tokens[0, -1] != self.backbone.eos_idx:
            raise ValueError("BOS/EOS boundary tokens are required")
        allowed = [self.backbone.alphabet.get_idx(a) for a in CANONICAL_AA]
        if allow_mask:
            allowed.append(self.backbone.mask_idx)
        if not torch.isin(tokens[0, 1:-1], tokens.new_tensor(allowed)).all():
            raise ValueError("Residues must be canonical amino acids (or binder MASK)")

    def forward_diagnostics(self, binder_tokens: Tensor, target_tokens: Tensor,
                            graph: InterfaceGraph) -> tuple[Tensor, LocalSwapDiagnostics]:
        graph.validate()
        self._validate_tokens(binder_tokens, graph.n_binder, allow_mask=True)
        n_target = target_tokens.shape[1] - 2 if target_tokens.ndim == 2 else 0
        self._validate_tokens(target_tokens, n_target, allow_mask=False)
        if graph.n_target != n_target:
            raise ValueError("Target residues do not match graph")

        self.backbone.eval()
        with torch.no_grad():
            target_out = self.backbone(target_tokens, repr_layers=[self.after_layer])
            binder_out = self.backbone(binder_tokens, repr_layers=[self.after_layer])
            target = target_out["representations"][self.after_layer][0, 1:-1]
            binder = binder_out["representations"][self.after_layer][0, 1:-1]
            base_logits = binder_out["logits"].detach()

        diag = self.head.forward_diagnostics(binder, target, graph)
        correction_vocab = diag.correction @ self.aa_projection.to(diag.correction.dtype)
        boundary = correction_vocab.new_zeros((1, 1, correction_vocab.shape[-1]))
        padded = torch.cat((boundary, correction_vocab[None], boundary), dim=1)
        return base_logits + padded, diag

    def forward(self, binder_tokens: Tensor, target_tokens: Tensor,
                graph: InterfaceGraph) -> Tensor:
        return self.forward_diagnostics(binder_tokens, target_tokens, graph)[0]
