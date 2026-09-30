"""Factorized target-context candidate for post-Gate-C attribution.

PURPOSE: Separate target sequence, target pose geometry and binder fold before
testing whether any target-pose signal improves masked native-residue likelihood.
This is an exploratory successor, not a demonstrated novel architecture.

INPUT: Already masked binder ESM states [Nb,D], independently encoded target
states [Nt,D], and the validated cross/intra GraphPair.
OUTPUT: Binder states [Nb,D] for the existing frozen ESM-2 later blocks/head.

The pose channel intentionally receives zero target hidden states. Its graph
topology and edge features carry geometry, while the sequence channel pools
target hidden states without graph edges. Joint adds both and the intrachain
branch from the same pre-update binder tensor. Gates start at exact identity.
No native binder label is read here. See POST_GATE_C_NOVELTY_AND_REDESIGN.md.
"""

import torch
from torch import Tensor, nn

from .adapter import CrossInterfaceAdapter
from .diagnostic_model import GraphPair


class SequenceMessage(nn.Module):
    """Graph-free target sequence context with a zero-initialized residual gate."""

    def __init__(self, dim: int, hidden_dim: int):
        super().__init__()
        self.message = nn.Sequential(
            nn.Linear(dim * 2, hidden_dim, bias=False),
            nn.GELU(),
            nn.Linear(hidden_dim, dim, bias=False),
        )
        self.gate = nn.Parameter(torch.zeros(()))

    def forward(self, binder: Tensor, target: Tensor) -> Tensor:
        if target.shape[0] == 0:
            raise ValueError("Sequence channel requires a target residue")
        pooled = target.mean(dim=0).expand_as(binder)
        return binder + self.gate.tanh() * self.message(torch.cat((binder, pooled), dim=-1))


class FactorizedTargetAdapter(nn.Module):
    """Research-only information-factorized residual with explicit ablations.

    Sequence and pose modes have different input information by design. Equal
    parameter counts alone do not make them equivalent predictors; report each
    conditioning difference alongside results. The graph-free sequence pool is
    deliberately simple so a pose gain must beat a useful target-only control.
    """

    MODES = {"sequence", "pose", "intra", "joint", "fold_sequence"}

    def __init__(self, dim: int, geometry: str = "ca", hidden_dim: int = 64,
                 mode: str = "joint", attention: str = "gatv2"):
        super().__init__()
        if mode not in self.MODES:
            raise ValueError("Unknown factorized mode")
        if geometry not in {"ca", "frames"}:
            raise ValueError("Unknown geometry")
        if attention not in {"gatv2", "mean"}:
            raise ValueError("Unsupported factorized attention")
        if dim <= 0 or hidden_dim <= 0:
            raise ValueError("Dimensions must be positive")
        self.mode = mode
        self.dim = dim
        edge_dim = 33 if geometry == "frames" else 16
        self.branches = nn.ModuleDict()
        if mode in {"sequence", "joint", "fold_sequence"}:
            self.branches["sequence"] = SequenceMessage(dim, hidden_dim)
        if mode in {"pose", "joint"}:
            self.branches["pose"] = CrossInterfaceAdapter(
                dim, edge_dim=edge_dim, hidden_dim=hidden_dim, attention=attention
            )
        if mode in {"intra", "joint", "fold_sequence"}:
            self.branches["intra"] = CrossInterfaceAdapter(
                dim, edge_dim=edge_dim, hidden_dim=hidden_dim, attention="gatv2"
            )
        self.last_updates = {}

    @property
    def query(self):
        # InterfaceESM checks only the input width. Avoid registering an alias.
        if "pose" in self.branches:
            return self.branches["pose"].query
        if "intra" in self.branches:
            return self.branches["intra"].query
        from types import SimpleNamespace
        return SimpleNamespace(in_features=self.dim)

    @property
    def pose_message(self):
        return self.branches["pose"]

    @property
    def intra_message(self):
        return self.branches["intra"]

    @property
    def sequence_gate(self):
        return self.branches["sequence"].gate

    def forward(self, binder: Tensor, target: Tensor, graphs: GraphPair) -> Tensor:
        graphs.validate()
        if binder.ndim != 2 or binder.shape != (graphs.n_binder, self.dim):
            raise ValueError("Binder states do not match graph and model")
        if target.ndim != 2 or target.shape != (graphs.n_target, self.dim):
            raise ValueError("Target states do not match graph and model")
        if binder.device != target.device:
            raise ValueError("Target and binder must share a device")
        result = binder
        self.last_updates = {}
        for name, branch in self.branches.items():
            if name == "sequence":
                update = branch(binder, target) - binder
            elif name == "pose":
                # Pose can read graph geometry, never target sequence states.
                update = branch(binder, torch.zeros_like(target), graphs.cross) - binder
            else:
                update = branch(binder, binder, graphs.intra) - binder
            result = result + update
            self.last_updates[name] = float(update.detach().norm(dim=-1).mean())
        return result
