"""Honest baseline interfaces: distinguish runnable code from external ports.

All comparison outputs use [N_binder,20] log probabilities, in AA_ORDER, with
boundary/padding tokens excluded. Each external runner must record its checkpoint,
tokenization, visible residues, structure inputs and decoding/scoring protocol.
ProteinMPNN's autoregressive NLL is not interchangeable with ESM masked NLL.
See EXPERIMENT_MATRIX.md for information-matched and task-level comparisons.
"""

from dataclasses import dataclass
from typing import Callable
import torch
from torch import Tensor, nn
from .model import InterfaceESM
from .adapter import CrossInterfaceAdapter
from .graph import InterfaceGraph, build_interface_graph

AA_ORDER = "ACDEFGHIKLMNPQRSTVWY"


@dataclass(frozen=True)
class BaselineInput:
    """One already-masked example; coordinates align to residue-token order."""
    binder_tokens: Tensor
    target_tokens: Tensor
    binder_ca: Tensor
    target_ca: Tensor
    graph: InterfaceGraph


def canonical_log_probs(logits: Tensor, alphabet) -> Tensor:
    """Renormalize over 20 canonical amino acids, excluding special token mass."""
    columns = [alphabet.get_idx(a) for a in AA_ORDER]
    return logits[0, 1:-1, columns].log_softmax(dim=-1)


class PlainESM2(nn.Module):
    """Sequence-only, frozen binder MLM baseline using official ESM-2 weights."""
    def __init__(self, backbone):
        super().__init__()
        self.backbone = backbone.requires_grad_(False).eval()

    def forward(self, example: BaselineInput) -> Tensor:
        self.backbone.eval()
        return canonical_log_probs(self.backbone(example.binder_tokens)["logits"],
                                   self.backbone.alphabet)


class GraphESM2(nn.Module):
    """Runnable cross-interface GAT/GATv2 comparison with identical input features."""
    def __init__(self, backbone, attention="gatv2", after_layer=3, hidden_dim=64):
        super().__init__()
        self.model = InterfaceESM(backbone, CrossInterfaceAdapter(
            backbone.embed_dim, hidden_dim=hidden_dim, attention=attention), after_layer)

    def forward(self, example: BaselineInput) -> Tensor:
        logits = self.model(example.binder_tokens, example.target_tokens, example.graph)
        return canonical_log_probs(logits, self.model.backbone.alphabet)


class PSTLikeStructuralComparator(nn.Module):
    """Runnable intra-binder mean-GNN residual ablation, inspired by PST.

    https://github.com/BorgwardtLab/PST injects GNN representations into Q/K/V
    within attention. THIS reduced comparator instead inserts a mean-message
    residual between layers. It isolates access to binder structure only; it is
    not a PST reproduction and must never be reported as beating published PST.
    Use an official PST port before making a comparison against that method.
    """
    def __init__(self, backbone, after_layer=3, hidden_dim=64):
        super().__init__()
        self.model = InterfaceESM(backbone, CrossInterfaceAdapter(
            backbone.embed_dim, hidden_dim=hidden_dim, attention="mean"),
            after_layer, context="binder")

    def forward(self, example: BaselineInput) -> Tensor:
        graph = build_interface_graph(example.binder_ca, example.binder_ca)
        keep = graph.edge_index[0] != graph.edge_index[1]
        graph = InterfaceGraph(graph.edge_index[:, keep], graph.edge_features[keep],
                               graph.n_target, graph.n_binder)
        logits = self.model(example.binder_tokens, example.target_tokens, graph)
        return canonical_log_probs(logits, self.model.backbone.alphabet)


class ExternalBaseline:
    """Explicit integration boundary, not a fake implementation or fallback.

    Provide a runner that accepts BaselineInput and returns canonical [Nb,20]
    log probabilities. An absent runner raises immediately. The external process
    must translate ESM token IDs back to sequences/masks; these IDs are NOT
    portable to another model. Use independent environments for ESMC and fair-esm.
    """
    def __init__(self, name: str, source: str, runner: Callable | None = None):
        self.name, self.source, self.runner = name, source, runner

    def __call__(self, example: BaselineInput) -> Tensor:
        if self.runner is None:
            raise NotImplementedError(f"{self.name} runner is not installed. Source: {self.source}")
        result = self.runner(example)
        n = example.binder_tokens.shape[1] - 2
        if not isinstance(result, Tensor) or result.shape != (n, 20):
            raise ValueError("Runner must return [N_binder,20] in AA_ORDER")
        if not torch.isfinite(result).all():
            raise ValueError("Runner returned non-finite log probabilities")
        if not torch.allclose(result.logsumexp(-1), result.new_zeros(n), atol=1e-4):
            raise ValueError("Runner output must be normalized log probabilities")
        return result


def esmc_interface(runner=None):
    """ESMC sequence baseline port: https://github.com/Biohub/esm ."""
    return ExternalBaseline("ESMC", "https://github.com/Biohub/esm", runner)


def proteinmpnn_interface(runner=None):
    """ProteinMPNN port: keep target chain fixed and document decoding order.

    Original implementation and multi-chain examples:
    https://github.com/dauparas/ProteinMPNN . Full-backbone inputs are richer than
    this MVP's C-alpha graph; record that difference rather than hide it.
    """
    return ExternalBaseline("ProteinMPNN", "https://github.com/dauparas/ProteinMPNN", runner)
