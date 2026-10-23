"""V58: geometry-disagreement-routed GATv2 BETWEEN ESM-2 transformer layers.

This is a mechanism hypothesis, not a novelty or affinity claim.
Frozen ESM-2 layers 4..6 and the native LM head consume modified layer-3 states.
Native and shifted target registrations pass through the same GATv2 weights;
a per-binder router decides the *size* of the native structural intervention.
A bounded latent change prevents unrestricted edits of ESM representations.
"""
from __future__ import annotations
import torch
from torch import nn
from torch.nn import functional as F

from .adapter import CrossInterfaceAdapter
from .cura_interface import counterfactual_registration
from .graph import InterfaceGraph


class InterlayerRegisteredGraph(nn.Module):
    """Drop-in adapter for InterfaceESM(after_layer=3).

    The original ESM layer output is [tokens, batch, dim]. InterfaceESM
    injects this adapter's output at the precise layer boundary. No final-logit
    shortcut exists.
    """
    def __init__(self, dim: int, *, attention: str = "gatv2",
                 max_relative_change: float = 0.12, probe_cf: bool = True):
        super().__init__()
        if not 0 < max_relative_change <= 1:
            raise ValueError("max_relative_change must be in (0,1]")
        self.graph = CrossInterfaceAdapter(dim, edge_dim=31, hidden_dim=64,
                                           attention=attention)
        # Start with a small but nonzero value to allow gradients throughout.
        with torch.no_grad():
            self.graph.gate.fill_(0.15)
        self.probe_cf = bool(probe_cf)
        self.max_relative_change = float(max_relative_change)
        self.router = nn.Sequential(nn.Linear(4, 16), nn.GELU(), nn.Linear(16, 1))
        with torch.no_grad():
            self.router[-1].bias.fill_(-1.5)
        self.last_diagnostics = {}

    def forward(self, binder: torch.Tensor, target: torch.Tensor,
                graph: InterfaceGraph) -> torch.Tensor:
        if binder.ndim != 2 or binder.size(0) != graph.n_binder:
            raise ValueError("Binder graph and embedding positions disagree")
        if target.ndim != 2 or target.size(0) != graph.n_target:
            raise ValueError("Target graph and embedding positions disagree")
        native = self.graph(binder, target, graph) - binder
        if self.probe_cf and graph.n_target >= 3:
            alt_graph = counterfactual_registration(
                graph, max(1, graph.n_target // 3))
            alt = self.graph(binder, target, alt_graph) - binder
            contrast = (native-alt).square().mean(-1).add(1e-8).sqrt()
        else:
            contrast = native.new_zeros(native.shape[0])
        native_norm = native.square().mean(-1).add(1e-8).sqrt()
        binder_norm = binder.square().mean(-1).add(1e-8).sqrt()
        degree = torch.bincount(graph.edge_index[1], minlength=graph.n_binder)
        coverage = torch.log1p(degree.to(binder.dtype)) / 5.0
        features = torch.stack([
            native_norm / binder_norm.clamp_min(1e-5),
            contrast / binder_norm.clamp_min(1e-5),
            coverage,
            binder_norm / 10.0,
        ], -1)
        utility = self.router(features).sigmoid().squeeze(-1)
        # Norm based cap: no one position's hidden change exceeds 12% of the
        # original representation norm, even under an overly confident router.
        weighted = native * utility[:, None]
        maximum = self.max_relative_change * binder_norm
        actual = weighted.square().mean(-1).add(1e-12).sqrt()
        ratio = (maximum / actual).clamp(max=1.0)
        update = weighted * ratio[:, None]
        self.last_diagnostics = {
            "mean_utility": utility.mean().detach(),
            "mean_contrast": contrast.mean().detach(),
            "mean_relative_change": (update.square().mean(-1).sqrt() /
                                     binder_norm.clamp_min(1e-5)).mean().detach(),
        }
        return binder + update


def guarded_sequence_loss(adapted_logits, base_logits, labels, mask,
                          *, kl_weight: float = 0.25, guard_weight: float = 0.5):
    """No experimental assays are used: sequence task only."""
    x = mask.nonzero().flatten()
    if len(x) == 0:
        raise ValueError("No masked native residue labels")
    # Full ESM vocab includes uncommon/edge tokens; both distributions match.
    z = adapted_logits[0, x+1]   # mask indices exclude BOS/EOS
    base = base_logits[x]    # cached masked ESM logits omit BOS/EOS
    y = labels[x]            # cached labels omit BOS/EOS
    native = F.cross_entropy(z, y)
    with torch.no_grad():
        reference = F.cross_entropy(base, y, reduction="none")
    pred = F.cross_entropy(z, y, reduction="none")
    kl = F.kl_div(z.log_softmax(-1), base.softmax(-1), reduction="batchmean")
    harm = F.relu(pred - reference).square().mean()
    loss = native + kl_weight * kl + guard_weight * harm
    return loss, {"nll": float(native.detach()),
                  "kl": float(kl.detach()), "harm": float(harm.detach())}


class RegisteredInterlayerESM(nn.Module):
    """Apply GATv2 inside ESM-2 layer 3, not after sequence predictions.

    Forward needs a *masked* binder token tensor, frozen target layer-3
    representations and a coordinate-derived interface graph. The ESM forward
    is unmodified except for the transient output hook after layer 3.
    """
    def __init__(self, backbone: nn.Module, adapter: InterlayerRegisteredGraph,
                 after_layer: int = 3):
        super().__init__()
        if not 1 <= after_layer < backbone.num_layers:
            raise ValueError("Invalid intervening ESM-2 layer")
        if adapter.graph.query.in_features != backbone.embed_dim:
            raise ValueError("GATv2 and ESM-2 dimensions must match")
        self.backbone = backbone.requires_grad_(False).eval()
        self.adapter = adapter
        self.after_layer = after_layer
        self._active = False

    def train(self, mode: bool = True):
        super().train(mode)
        self.backbone.eval()
        return self

    def forward(self, binder_tokens, target_states, graph):
        graph.validate()
        if self._active:
            raise RuntimeError("Reentrant ESM-2 forward hooks are not supported")
        if binder_tokens.shape != (1, graph.n_binder + 2):
            raise ValueError("ESM binder tokens must be [1, Nb+2]")
        if target_states.shape != (graph.n_target, self.backbone.embed_dim):
            raise ValueError("Target layer-3 representations mismatch graph")
        if (binder_tokens[0, 0].item() != self.backbone.cls_idx or
                binder_tokens[0, -1].item() != self.backbone.eos_idx):
            raise ValueError("BOS and EOS must be present")
        if target_states.requires_grad:
            raise ValueError("Frozen target states should be detached")
        self._active = True
        handle = None
        try:
            self.backbone.eval()
            def hook(module, inputs, output):
                layer_states, attn = output
                updated = self.adapter(layer_states[1:-1, 0],
                                       target_states, graph)
                return torch.cat(
                    (layer_states[:1], updated[:, None, :], layer_states[-1:]), 0
                ), attn
            handle = self.backbone.layers[self.after_layer - 1].register_forward_hook(hook)
            return self.backbone(binder_tokens)["logits"]
        finally:
            if handle is not None:
                handle.remove()
            self._active = False

