"""V57 conservative, internally active ESM-2 + GATv2 inference head.

This module consumes frozen ESM-2 layer-3 states and final ESM-2 logits.
The learned interface correction has an explicit per-logit trust region.
Neither the graph nor the router may alter logits by more than cap.
"""
from __future__ import annotations

import math
import torch
from torch import nn
from torch.nn import functional as F
from .adapter import CrossInterfaceAdapter


class ConstrainedInterfaceHead(nn.Module):
    def __init__(self, dim: int, vocab: int, *, attention: str = "gatv2",
                 max_logit_shift: float = 0.15):
        super().__init__()
        if max_logit_shift <= 0:
            raise ValueError("max_logit_shift must be positive")
        self.max_logit_shift = float(max_logit_shift)
        self.graph = CrossInterfaceAdapter(dim, edge_dim=31, hidden_dim=64,
                                           attention=attention)
        with torch.no_grad():
            self.graph.gate.fill_(0.1)
        self.residual_logits = nn.Linear(dim, vocab, bias=False)
        nn.init.normal_(self.residual_logits.weight, std=0.002)
        self.router = nn.Sequential(nn.Linear(4, 16), nn.GELU(),
                                    nn.Linear(16, 1))
        with torch.no_grad():
            self.router[-1].bias.fill_(-2.0)

    def forward(self, binder_h, target_h, base_logits, graph):
        if not torch.isfinite(base_logits).all():
            raise ValueError("Nonfinite ESM logits")
        delta = self.graph(binder_h, target_h, graph) - binder_h
        p = base_logits.softmax(dim=-1)
        entropy = -(p * p.clamp_min(1e-12).log()).sum(-1) / math.log(base_logits.shape[-1])
        degree = torch.bincount(graph.edge_index[1], minlength=graph.n_binder)
        degree = torch.log1p(degree.to(base_logits.dtype)) / 5
        confidence = p.amax(-1)
        magnitude = delta.square().mean(dim=-1).add(1e-8).sqrt()
        features = torch.stack((entropy, confidence, degree, magnitude), dim=-1)
        utility = self.router(features).sigmoid().squeeze(-1)
        raw_shift = utility.unsqueeze(-1) * self.residual_logits(delta)
        correction = self.max_logit_shift * torch.tanh(raw_shift / self.max_logit_shift)
        if not torch.isfinite(correction).all():
            raise FloatingPointError("Nonfinite graph correction")
        return {"fused": base_logits + correction, "correction": correction,
                "utility": utility, "native_residual": delta}


def constrained_loss(output, base, labels, mask, *, kl_weight: float = 0.5,
                     excess_weight: float = 0.1):
    chosen = mask.nonzero().flatten()
    if not len(chosen):
        raise ValueError("No masked binder residues")
    base_sel = base[chosen]
    final_sel = output["fused"][chosen]
    y = labels[chosen]
    ce = F.cross_entropy(final_sel, y)
    # Anchor to ESM rather than using a self-labelled in-sample teacher.
    kl = F.kl_div(final_sel.log_softmax(-1), base_sel.softmax(-1),
                  reduction="batchmean")
    with torch.no_grad():
        baseline_ce = F.cross_entropy(base_sel, y, reduction="none")
    final_ce = F.cross_entropy(final_sel, y, reduction="none")
    harm = F.relu(final_ce - baseline_ce).square().mean()
    loss = ce + kl_weight * kl + excess_weight * harm
    return loss, {"ce": float(ce.detach()), "kl": float(kl.detach()),
                  "harm": float(harm.detach())}

