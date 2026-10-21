"""Experimental internal V49 -> GATv2 -> frozen ESM-2 adapter.

NOT an independently validated protein-design model. Frozen V49 is unchanged.
The scores are known-reference mutation-response estimates, not stability,
docking or binding predictions unless the original response data measured that.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
import math
import torch
from torch import Tensor, nn
from torch.nn import functional as F

from .adapter import CrossInterfaceAdapter
from .graph import InterfaceGraph
from .model import InterfaceESM

AA_ORDER = "ACDEFGHIKLMNPQRSTVWY"


@dataclass(frozen=True)
class V49ResponsePanel:
    scores: Tensor     # binder residue x 20 possible mutant amino acids
    available: Tensor  # bool, distinguishes missing responses from score zero

    def validate(self, n: int) -> None:
        if self.scores.shape != (n, 20):
            raise ValueError("V49 panel must be [n_binder,20]")
        if self.available.shape != (n, 20) or self.available.dtype != torch.bool:
            raise ValueError("availability must be bool [n_binder,20]")
        if not self.scores.is_floating_point() or not torch.isfinite(self.scores).all():
            raise ValueError("V49 response scores must be finite floats")
        if self.scores.device != self.available.device:
            raise ValueError("V49 scores/availability device mismatch")

    def to(self, device: str | torch.device) -> "V49ResponsePanel":
        return V49ResponsePanel(self.scores.to(device), self.available.to(device))


def panel_from_v49_predictions(
    known_reference: str,
    mutations: Sequence[tuple[int, str, str]],
    predicted_responses: Sequence[float],
) -> V49ResponsePanel:
    """Map exact mutation IDs to the known reference, zero-based positions.

    No silent canonical/construct numbering or sequence alignment is permitted.
    The caller must first establish a trusted mapping of mutation identities.
    """
    seq = known_reference.upper()
    if not seq or set(seq) - set(AA_ORDER):
        raise ValueError("Known reference must contain only 20 canonical amino acids")
    if len(mutations) != len(predicted_responses):
        raise ValueError("Mutation and score counts disagree")
    values = torch.zeros(len(seq), 20)
    available = torch.zeros(len(seq), 20, dtype=torch.bool)
    for (index, wt, mut), value in zip(mutations, predicted_responses):
        if type(index) is not int or not 0 <= index < len(seq):
            raise ValueError("Mutation index must be zero-based and binder-local")
        if str(wt).upper() != seq[index]:
            raise ValueError("Mutation WT identity does not match reference")
        aa = str(mut).upper()
        if aa not in AA_ORDER or aa == seq[index]:
            raise ValueError("Mutation must be a non-native canonical amino acid")
        if not math.isfinite(float(value)):
            raise ValueError("Nonfinite mutation score")
        k = AA_ORDER.index(aa)
        if available[index, k]:
            raise ValueError("Duplicate mutation identity")
        available[index, k] = True
        values[index, k] = float(value)
    result = V49ResponsePanel(values, available)
    result.validate(len(seq))
    return result


class V49InternalGATv2(CrossInterfaceAdapter):
    """V49 modulates target-interface attention and ESM-2 intermediate states.

    The native graph message gate is inherited. Two new gates start at zero:
    (a) a receiver-specific attention-logit modulation and
    (b) an explicit intermediate hidden-state modulation.
    """

    def __init__(self, dim: int, edge_dim: int = 16, hidden_dim: int = 64):
        super().__init__(dim, edge_dim=edge_dim, hidden_dim=hidden_dim,
                         attention="gatv2")
        self.response_embed = nn.Linear(40, hidden_dim, bias=False)
        self.response_hidden = nn.Linear(hidden_dim, dim, bias=False)
        self.attention_condition_gate = nn.Parameter(torch.zeros(()))
        self.response_hidden_gate = nn.Parameter(torch.zeros(()))

    def _embed(self, response: V49ResponsePanel) -> tuple[Tensor, Tensor]:
        # Normalize a response panel using available numeric entries only.
        # This is NOT cross-assay calibration or learned response confidence.
        m = response.available
        rows = m.any(dim=1, keepdim=True).to(response.scores.dtype)
        if m.any():
            seen = response.scores[m]
            centered = ((response.scores - seen.mean()) /
                         seen.std(unbiased=False).clamp_min(1e-5)).clamp(-4, 4)
            centered = centered * m
        else:
            centered = torch.zeros_like(response.scores)
        enc = self.response_embed(torch.cat((centered, m.to(centered.dtype)), -1))
        return enc * rows, rows

    def forward(self, binder: Tensor, target: Tensor, graph: InterfaceGraph,
                response: V49ResponsePanel | None = None) -> Tensor:
        if response is None:
            return super().forward(binder, target, graph)
        graph.validate()
        response.validate(graph.n_binder)
        if binder.shape != (graph.n_binder, self.query.in_features):
            raise ValueError("Binder states/graph mismatch")
        if target.shape != (graph.n_target, self.key.in_features):
            raise ValueError("Target states/graph mismatch")
        if graph.edge_features.shape[1] != self.edge.in_features:
            raise ValueError("Geometric edge feature width mismatch")
        if any(t.device != binder.device for t in
               (target, graph.edge_index, graph.edge_features, response.scores)):
            raise ValueError("Model, response and graph must share a device")
        enc, rows = self._embed(response)
        enc = enc.to(dtype=binder.dtype)
        src, dst = graph.edge_index
        edges = graph.edge_features.to(dtype=binder.dtype)
        joint = (self.query(binder)[dst] + self.key(target)[src] +
                 self.edge(edges) + torch.tanh(self.attention_condition_gate)*enc[dst])
        attn_logits = self.score(F.leaky_relu(joint,negative_slope=0.2)).squeeze(-1)
        values = self.value(target)[src] + self.edge_value(edges)
        messages = []
        for i in range(graph.n_binder):
            active = dst == i
            if active.any():
                weights = attn_logits[active].softmax(0)
                messages.append((weights[:, None]*values[active]).sum(0))
            else:
                messages.append(binder.new_zeros(self.value.out_features))
        geom_delta = self.output(torch.stack(messages))
        v49_delta = self.response_hidden(enc) * rows
        return (binder + torch.tanh(self.gate)*geom_delta +
                torch.tanh(self.response_hidden_gate)*v49_delta)


class V49ConditionedInterfaceESM(InterfaceESM):
    """Call the new adapter inside the real ESM-2 Transformer hook.

    Reject V49 features at masked-native-residue positions: the V49 mutation
    identity includes the known WT amino acid and would leak the answer.
    """

    def __init__(self, backbone: nn.Module, adapter: V49InternalGATv2,
                 after_layer: int = 3):
        super().__init__(backbone, adapter, after_layer=after_layer, context="target")

    def forward(self, binder_tokens: Tensor, target_tokens: Tensor,
                graph: InterfaceGraph,
                response: V49ResponsePanel | None = None) -> Tensor:
        if self._active:
            raise RuntimeError("Concurrent forward unsupported")
        graph.validate()
        self._validate_tokens(binder_tokens, graph.n_binder, allow_mask=True)
        self._validate_tokens(target_tokens, graph.n_target, allow_mask=False)
        if response is not None:
            response.validate(graph.n_binder)
            native_mask = binder_tokens[0, 1:-1] == self.backbone.mask_idx
            if torch.any(native_mask & response.available.any(-1)):
                raise ValueError("Hidden native WT would leak via V49 features")
        self._active = True
        handle = None
        try:
            self.backbone.eval()
            with torch.no_grad():
                target = self.backbone(target_tokens, repr_layers=[self.after_layer])[
                    "representations"][self.after_layer][0, 1:-1]
            def intervene(module, inputs, output):
                states, attention = output
                updated = self.adapter(states[1:-1, 0], target, graph, response)
                return torch.cat((states[:1], updated[:, None], states[-1:]), 0), attention
            handle = self.backbone.layers[self.after_layer-1].register_forward_hook(intervene)
            return self.backbone(binder_tokens)["logits"]
        finally:
            if handle is not None:
                handle.remove()
            self._active = False
