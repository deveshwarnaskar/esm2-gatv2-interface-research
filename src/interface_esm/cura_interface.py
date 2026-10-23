"""CURA-IF pilot: ESM-2 layer-3 sequence states + GATv2 graph residual.

Frozen ESM-2 produces layer-3 states and final logits; trainable GATv2
computes a native-interface correction and counterfactual comparison.
This is a development-only, post-logit prototype, not the previous
inside-transformer V52 hook. No target-specific experimental measurements.
"""
from __future__ import annotations
import torch
from torch import nn
from torch.nn import functional as F
from .adapter import CrossInterfaceAdapter
from .graph import InterfaceGraph


def counterfactual_registration(graph: InterfaceGraph, shift: int) -> InterfaceGraph:
    """Wrong target registration with identical edge count, degree and geometry features.

    A shifted target index is a diagnostic negative, not a physically
    recomputed alternative pose. No labels or target residue identities used.
    """
    graph.validate()
    if graph.n_target < 3 or not 1 <= shift < graph.n_target:
        raise ValueError("Need >=3 target residues and a nonzero valid shift")
    src, dst = graph.edge_index
    edges = torch.stack(((src + shift) % graph.n_target, dst))
    cf = InterfaceGraph(edges, graph.edge_features.clone(), graph.n_target, graph.n_binder)
    cf.validate()
    return cf


class CURAInterface(nn.Module):
    def __init__(self, dim: int, vocab: int, *, attention: str = "gatv2"):
        super().__init__()
        self.graph = CrossInterfaceAdapter(dim, edge_dim=31, hidden_dim=64, attention=attention)
        with torch.no_grad():
            self.graph.gate.fill_(0.1)
        self.residual_logits = nn.Linear(dim, vocab, bias=False)
        nn.init.normal_(self.residual_logits.weight, std=0.002)
        self.router = nn.Sequential(nn.Linear(5, 32), nn.GELU(), nn.Linear(32, 1))
        with torch.no_grad():
            self.router[-1].bias.fill_(-2.0)

    def forward(self, h_binder, h_target, base_logits, native_graph, *, shift=1):
        native = self.graph(h_binder, h_target, native_graph) - h_binder
        cf_graph = counterfactual_registration(native_graph, shift)
        cf = self.graph(h_binder, h_target, cf_graph) - h_binder
        p = base_logits.softmax(-1)
        entropy = -(p * p.clamp_min(1e-12).log()).sum(-1) / torch.log(
            base_logits.new_tensor(float(base_logits.shape[-1])))
        confidence = p.amax(-1)
        sep = ((native - cf).square().mean(-1) + 1e-8).sqrt()
        magnitude = (native.square().mean(-1) + 1e-8).sqrt()
        degree = torch.bincount(native_graph.edge_index[1], minlength=native_graph.n_binder)
        degree = torch.log1p(degree.to(dtype=base_logits.dtype))
        features = torch.stack((entropy, confidence, sep, magnitude, degree / 5.0), dim=-1)
        utility = torch.sigmoid(self.router(features)).squeeze(-1)
        correction = self.residual_logits(native)
        counter_correction = self.residual_logits(cf)
        return {
            "fused": base_logits + utility[:, None] * correction,
            "always_on": base_logits + correction,
            "counterfactual": base_logits + utility[:, None] * counter_correction,
            "utility": utility,
            "native_residual": native,
            "counterfactual_residual": cf,
        }


def loss_terms(out, base, labels, mask, *, weights=(0.25, 0.25, 0.1)):
    selected = mask.nonzero().flatten()
    if not len(selected):
        raise ValueError("No masked interface residues")
    def ce(logits):
        return F.cross_entropy(logits[selected], labels[selected], reduction="none")
    base_ce = ce(base)
    fused_ce = ce(out["fused"])
    cf_ce = ce(out["counterfactual"])
    # Utility teacher uses the same trained structural branch, without routing.
    with torch.no_grad():
        helpful = (ce(out["always_on"]) < base_ce).float()
    u = out["utility"][selected]
    main = fused_ce.mean()
    cf = F.relu(0.05 + fused_ce - cf_ce).mean()
    utility = F.binary_cross_entropy(u.clamp(1e-6, 1-1e-6), helpful)
    guard = F.relu(fused_ce - base_ce - 0.01).mean()
    total = main + weights[0] * cf + weights[1] * utility + weights[2] * guard
    return total, {"masked": float(main.detach()), "cf": float(cf.detach()),
                   "utility": float(utility.detach()), "guard": float(guard.detach())}

