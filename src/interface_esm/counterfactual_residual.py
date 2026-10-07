"""Counterfactual target-interface residual scaffold.

This module implements the minimum identifiable mechanism from the novelty-first
successor specification. It is a research scaffold, not a novelty claim.

The binder-only model owns the base amino-acid logits. This module can only
produce an explicit target/interface logit correction. It never predicts a
backbone and it is not a docking-quality classifier.
"""

from dataclasses import dataclass

import torch
from torch import Tensor, nn
from torch.nn import functional as F

from .graph import InterfaceGraph


N_AA = 20


@dataclass(frozen=True)
class ResidualOutput:
    """Conditioned logits plus the explicit target-interface correction."""

    conditioned_logits: Tensor
    residual_logits: Tensor
    neighbor_mask: Tensor


def center_amino_acid_residual(delta: Tensor) -> Tensor:
    """Remove the per-residue all-amino-acid offset from a logit correction."""
    if delta.ndim != 2 or delta.shape[-1] != N_AA:
        raise ValueError("delta must have shape [N_binder, 20]")
    return delta - delta.mean(dim=-1, keepdim=True)


def center_across_targets(residuals: Tensor, weights: Tensor | None = None) -> Tensor:
    """Remove target-common mutation effects from a panel of residual logits.

    Args:
        residuals: Tensor with shape ``[N_target, N_binder, 20]``.
        weights: Optional non-negative target weights ``[N_target]``. The
            weights are normalized internally and must have positive sum.

    Returns:
        A tensor of the same shape whose weighted mean across target contexts
        is exactly zero (up to floating-point precision) for every
        binder-position/amino-acid cell.

    This is an identifiability gauge, not a claim that centering perfectly
    measures folding or expression. Direct quality measurements remain
    separate when they are available.
    """
    if residuals.ndim != 3 or residuals.shape[-1] != N_AA:
        raise ValueError("residuals must have shape [N_target, N_binder, 20]")
    n_target = residuals.shape[0]
    if n_target == 0:
        raise ValueError("at least one target context is required")
    if weights is None:
        weights = residuals.new_ones(n_target)
    else:
        if weights.ndim != 1 or weights.shape[0] != n_target:
            raise ValueError("weights must have shape [N_target]")
        weights = weights.to(device=residuals.device, dtype=residuals.dtype)
    if not torch.isfinite(weights).all() or (weights < 0).any():
        raise ValueError("weights must be finite and non-negative")
    total = weights.sum()
    if not torch.isfinite(total) or total <= 0:
        raise ValueError("weights must have positive finite sum")
    normalized = weights / total
    mean = (residuals * normalized[:, None, None]).sum(dim=0, keepdim=True)
    return residuals - mean


def mutation_residual_shift(residual_logits: Tensor, positions: Tensor,
                            wt_tokens: Tensor, mutant_tokens: Tensor) -> Tensor:
    """Return ``u_i(mutant)-u_i(wt)`` for measured substitutions.

    ``residual_logits`` has shape ``[N_binder, 20]``. ``positions``,
    ``wt_tokens`` and ``mutant_tokens`` are aligned one-dimensional long
    tensors. The helper intentionally operates only on the target residual,
    leaving the binder-only ProteinMPNN prior outside the interaction
    estimand.
    """
    if residual_logits.ndim != 2 or residual_logits.shape[-1] != N_AA:
        raise ValueError("residual_logits must have shape [N_binder, 20]")
    for name, value in (
        ("positions", positions),
        ("wt_tokens", wt_tokens),
        ("mutant_tokens", mutant_tokens),
    ):
        if value.dtype != torch.long or value.ndim != 1:
            raise ValueError(f"{name} must be a one-dimensional long tensor")
    if not (positions.shape == wt_tokens.shape == mutant_tokens.shape):
        raise ValueError("positions, wt_tokens and mutant_tokens must align")
    if positions.numel() == 0:
        return residual_logits.new_empty((0,))
    if positions.min() < 0 or positions.max() >= residual_logits.shape[0]:
        raise ValueError("mutation position is outside the binder")
    if wt_tokens.min() < 0 or wt_tokens.max() >= N_AA:
        raise ValueError("wild-type token is outside the 20-amino-acid alphabet")
    if mutant_tokens.min() < 0 or mutant_tokens.max() >= N_AA:
        raise ValueError("mutant token is outside the 20-amino-acid alphabet")
    return (residual_logits[positions, mutant_tokens]
            - residual_logits[positions, wt_tokens])


def target_differential_score(target_a_residual: Tensor, target_b_residual: Tensor,
                              positions: Tensor, wt_tokens: Tensor,
                              mutant_tokens: Tensor) -> Tensor:
    """Compute the predicted same-mutation target differential.

    The returned value is

    ``[u(mut,t_a)-u(wt,t_a)] - [u(mut,t_b)-u(wt,t_b)]``.

    Any target-independent per-mutation offset therefore cancels exactly.
    """
    if target_a_residual.shape != target_b_residual.shape:
        raise ValueError("target residual tensors must have identical shape")
    return (
        mutation_residual_shift(target_a_residual, positions, wt_tokens, mutant_tokens)
        - mutation_residual_shift(target_b_residual, positions, wt_tokens, mutant_tokens)
    )


class GeometricInterfaceResidual(nn.Module):
    """Predict a target-conditioned amino-acid logit residual.

    The interaction operator is deliberately ordinary geometry-conditioned
    cross attention. The research hypothesis lives in the explicit P0-versus-PG
    decomposition and counterfactual objective, not in claiming a new attention
    layer.

    Empty-neighborhood residues receive an exact zero correction. By default the
    binder-only logits and binder representation are detached before the
    target-conditioned branch uses them. Therefore a target-conditioned loss
    cannot silently rewrite the binder-only foundation. Set ``detach_base=False``
    only for an explicitly declared joint-training ablation.
    """

    def __init__(self, binder_dim: int, target_dim: int, edge_dim: int,
                 hidden_dim: int = 96, detach_base: bool = True):
        super().__init__()
        if min(binder_dim, target_dim, edge_dim, hidden_dim) <= 0:
            raise ValueError("all dimensions must be positive")
        self.binder_dim = binder_dim
        self.target_dim = target_dim
        self.edge_dim = edge_dim
        self.detach_base = detach_base

        self.query = nn.Linear(binder_dim, hidden_dim, bias=False)
        self.key = nn.Linear(target_dim, hidden_dim, bias=False)
        self.edge_score = nn.Linear(edge_dim, hidden_dim, bias=False)
        self.score = nn.Linear(hidden_dim, 1, bias=False)

        self.target_value = nn.Linear(target_dim, hidden_dim, bias=False)
        self.edge_value = nn.Linear(edge_dim, hidden_dim, bias=False)
        self.residual_head = nn.Sequential(
            nn.Linear(binder_dim + hidden_dim, hidden_dim),
            nn.GELU(),
            nn.Linear(hidden_dim, N_AA),
        )

    def forward(self, binder_hidden: Tensor, target_hidden: Tensor,
                base_logits: Tensor, graph: InterfaceGraph) -> ResidualOutput:
        graph.validate()
        if binder_hidden.shape != (graph.n_binder, self.binder_dim):
            raise ValueError("binder_hidden shape does not match graph/model")
        if target_hidden.shape != (graph.n_target, self.target_dim):
            raise ValueError("target_hidden shape does not match graph/model")
        if base_logits.shape != (graph.n_binder, N_AA):
            raise ValueError("base_logits must have shape [N_binder, 20]")
        if graph.edge_features.shape[1] != self.edge_dim:
            raise ValueError("graph edge feature width does not match model")
        if not (binder_hidden.device == target_hidden.device == base_logits.device
                == graph.edge_features.device):
            raise ValueError("states, logits and graph must share a device")

        base = base_logits.detach() if self.detach_base else base_logits
        binder_context = binder_hidden.detach() if self.detach_base else binder_hidden
        src, dst = graph.edge_index
        neighbor_mask = torch.zeros(graph.n_binder, dtype=torch.bool,
                                    device=binder_hidden.device)
        if src.numel() == 0:
            residual = base_logits.new_zeros(base_logits.shape)
            return ResidualOutput(base, residual, neighbor_mask)

        edges = graph.edge_features.to(binder_context.dtype)
        joint = (self.query(binder_context)[dst]
                 + self.key(target_hidden)[src]
                 + self.edge_score(edges))
        scores = self.score(F.silu(joint)).squeeze(-1)
        values = self.target_value(target_hidden)[src] + self.edge_value(edges)

        messages = []
        for i in range(graph.n_binder):
            incoming = dst == i
            if incoming.any():
                neighbor_mask[i] = True
                weights = scores[incoming].softmax(dim=0)
                messages.append((weights[:, None] * values[incoming]).sum(dim=0))
            else:
                messages.append(binder_context.new_zeros(self.target_value.out_features))

        messages = torch.stack(messages)
        # Make the correction identifiable as an interface-message effect rather
        # than allowing this branch to become a second binder-only inverse folder.
        # Binder context may modulate a target message, but it cannot create a
        # correction when that message is exactly zero.
        conditioned_raw = self.residual_head(torch.cat((binder_context, messages), dim=-1))
        zero_message = torch.zeros_like(messages)
        binder_only_raw = self.residual_head(
            torch.cat((binder_context, zero_message), dim=-1))
        raw_delta = conditioned_raw - binder_only_raw
        residual = center_amino_acid_residual(raw_delta)
        residual = residual * neighbor_mask[:, None].to(residual.dtype)
        return ResidualOutput(base + residual, residual, neighbor_mask)


def native_log_utility(base_logits: Tensor, conditioned_logits: Tensor,
                       native_tokens: Tensor, *, detach_base: bool = True) -> Tensor:
    """Realized residue-wise target contribution U_i(G) for native labels.

    The binder-only reference is stop-gradient by default so target-conditioned
    objectives cannot update P0 through this utility term.
    """
    if base_logits.shape != conditioned_logits.shape:
        raise ValueError("base and conditioned logits must have identical shapes")
    if base_logits.ndim != 2 or base_logits.shape[-1] != N_AA:
        raise ValueError("logits must have shape [N, 20]")
    if native_tokens.dtype != torch.long or native_tokens.shape != base_logits.shape[:1]:
        raise ValueError("native_tokens must be a long tensor [N]")
    if native_tokens.numel() and (native_tokens.min() < 0 or native_tokens.max() >= N_AA):
        raise ValueError("native token is outside the 20-amino-acid alphabet")
    rows = torch.arange(base_logits.shape[0], device=base_logits.device)
    base_ref = base_logits.detach() if detach_base else base_logits
    log_p0 = base_ref.log_softmax(-1)[rows, native_tokens]
    log_pg = conditioned_logits.log_softmax(-1)[rows, native_tokens]
    return log_pg - log_p0


def counterfactual_margin_loss(native_utility: Tensor, wrong_utility: Tensor,
                               interface_mask: Tensor, margin: float = 0.2) -> Tensor:
    """Require U(G+) to exceed U(G-) on interface residues by a margin."""
    if native_utility.shape != wrong_utility.shape or native_utility.ndim != 1:
        raise ValueError("utility tensors must have the same shape [N]")
    if interface_mask.dtype != torch.bool or interface_mask.shape != native_utility.shape:
        raise ValueError("interface_mask must be boolean [N]")
    if margin < 0:
        raise ValueError("margin must be nonnegative")
    if not interface_mask.any():
        return native_utility.sum() * 0.0
    return F.relu(margin - native_utility[interface_mask]
                  + wrong_utility[interface_mask]).mean()


def noninterface_invariance_loss(base_logits: Tensor, conditioned_logits: Tensor,
                                 noninterface_mask: Tensor, *,
                                 detach_base: bool = True) -> Tensor:
    """KL(P_G || P_0) where non-interface residues should ignore the target.

    P0 is a fixed reference by default; opt out only in a declared ablation.
    """
    if base_logits.shape != conditioned_logits.shape or base_logits.ndim != 2:
        raise ValueError("logit tensors must have identical shape [N,20]")
    if base_logits.shape[-1] != N_AA:
        raise ValueError("logits must have 20 amino-acid columns")
    if noninterface_mask.dtype != torch.bool or noninterface_mask.shape != base_logits.shape[:1]:
        raise ValueError("noninterface_mask must be boolean [N]")
    if not noninterface_mask.any():
        return conditioned_logits.sum() * 0.0
    base_ref = base_logits.detach() if detach_base else base_logits
    log_pg = conditioned_logits[noninterface_mask].log_softmax(-1)
    log_p0 = base_ref[noninterface_mask].log_softmax(-1)
    p_g = log_pg.exp()
    return (p_g * (log_pg - log_p0)).sum(dim=-1).mean()
