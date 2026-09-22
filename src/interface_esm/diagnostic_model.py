"""PURPOSE: Controlled cross/intrachain subarchitectures around unchanged ESM-2.
BIOLOGICAL MEANING: Separate the binder's local fold from its target interface.
INPUT: Aligned pair, graph choice, masked binder hidden states and frozen target.
OUTPUT: Binder states updated by cross, intra, or parallel cross+intra GATv2.
SHAPES: hidden [Nb,D]/[Nt,D]; each graph [2,E], features [E,16 or 33].
MATH: h'=h+tanh(gt)*Mt(h,t,Gt)+tanh(gb)*Mb(h,h,Gb). Both messages use the SAME
pre-update masked h; no unmasked binder embedding is cached. A zero gate is identity.
Graphs share 16 RBF centers over 0..16 Angstroms; connectivity alone varies.
PREREQUISITES: Directed bipartite graphs, self-loops, masked tokens, residual sums.
SOURCES: https://arxiv.org/abs/2105.14491 ; https://github.com/tech-srl/how_attentive_are_gats
Structural conditioning precedent: https://proceedings.mlr.press/v202/zheng23a.html
This diagnostic architecture is not itself a claimed novel contribution.
"""

from dataclasses import dataclass
import torch
from torch import nn
from .graph import InterfaceGraph
from .geometry import with_local_frames
from .adapter import CrossInterfaceAdapter


@dataclass(frozen=True)
class GraphPair:
    cross: InterfaceGraph
    intra: InterfaceGraph

    @property
    def n_target(self):
        return self.cross.n_target

    @property
    def n_binder(self):
        return self.cross.n_binder

    def validate(self):
        self.cross.validate()
        self.intra.validate()
        if self.intra.n_target != self.n_binder or self.intra.n_binder != self.n_binder:
            raise ValueError("Intrachain graph has wrong residue scope")

    def to(self, device):
        return GraphPair(self.cross.to(device), self.intra.to(device))


def diagnostic_graph(source, binder, connectivity="8", geometry="ca", *, intra=False):
    """Bounded kNN: up to 8 observed neighbors within 16 A; never connect padding.

    Radius options are 8/10/12 A. Self-edges are excluded for intrachain graphs.
    Neighbor ties use ascending source index. Evaluation masks stay native-8-A.
    """
    if connectivity not in {"8", "10", "12", "knn8"} or geometry not in {
        "ca",
        "frames",
    }:
        raise ValueError("Unknown diagnostic graph configuration")
    source.validate()
    binder.validate()
    d = torch.cdist(source.backbone[:, 1], binder.backbone[:, 1])
    valid = source.atom_mask[:, 1, None] & binder.atom_mask[None, :, 1]
    if intra:
        if d.shape[0] != d.shape[1]:
            raise ValueError("Intra graph must be square")
        valid = valid & ~torch.eye(len(d), dtype=torch.bool, device=d.device)
    eligible = valid & (d <= (16.0 if connectivity == "knn8" else float(connectivity)))
    if connectivity == "knn8":
        ranked = d.masked_fill(~eligible, float("inf")).argsort(dim=0, stable=True)[:8]
        selected = torch.zeros_like(eligible)
        selected.scatter_(0, ranked, True)
        eligible &= selected
    src, dst = eligible.nonzero(as_tuple=True)
    centers = torch.linspace(0, 16, 16, dtype=d.dtype, device=d.device)
    rbf = torch.exp(-((d[src, dst, None] - centers) / (16 / 15)).square())
    graph = InterfaceGraph(
        torch.stack((src, dst)), rbf, len(source.sequence), len(binder.sequence)
    )
    if geometry == "frames":
        graph = with_local_frames(graph, source, binder)
    graph.validate()
    return graph


def graphs_for_pair(pair, connectivity, geometry):
    return GraphPair(
        diagnostic_graph(pair.target, pair.binder, connectivity, geometry),
        diagnostic_graph(pair.binder, pair.binder, connectivity, geometry, intra=True),
    )


class DiagnosticAdapter(nn.Module):
    """Parallel residual ablation; both has twice the branch parameters, disclosed.

    Instrumentation stores detached scalar norms only, never autograd tensors.
    This wrapper uses the existing, tested CrossInterfaceAdapter for each branch.
    """

    def __init__(self, dim, scope="cross", geometry="ca", hidden_dim=64):
        super().__init__()
        if scope not in {"cross", "intra", "both"}:
            raise ValueError("Unknown context scope")
        names = ["cross", "intra"] if scope == "both" else [scope]
        self.branches = nn.ModuleDict(
            {
                name: CrossInterfaceAdapter(
                    dim,
                    33 if geometry == "frames" else 16,
                    hidden_dim=hidden_dim,
                    attention="gatv2",
                )
                for name in names
            }
        )
        self.last_updates = {}

    @property
    def query(self):
        return next(iter(self.branches.values())).query

    def forward(self, binder, target, graphs):
        graphs.validate()
        total = torch.zeros_like(binder)
        self.last_updates = {}
        for name, branch in self.branches.items():
            graph = getattr(graphs, name)
            source = target if name == "cross" else binder
            update = branch(binder, source, graph) - binder
            total = total + update
            self.last_updates[name] = float(update.detach().norm(dim=-1).mean())
        return binder + total
