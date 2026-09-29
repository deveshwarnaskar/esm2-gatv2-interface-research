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


class FactorizedTargetAdapter(nn.Module):
    """Research-only information-factorized residual with explicit ablations.

    Sequence and pose modes have different input information by design. Equal
    parameter counts alone do not make them equivalent predictors; report each
    conditioning difference alongside results. The graph-free sequence pool is
    deliberately simple so a pose gain must beat a useful target-only control.
    """

    MODES = {"sequence", "pose", "intra", "joint"}

    def __init__(self, dim: int, geometry: str = "ca", hidden_dim: int = 64,
                 mode: str = "joint"):
        super().__init__()
        if mode not in self.MODES:
            raise ValueError("Unknown factorized mode")
        if geometry not in {"ca", "frames"}:
            raise ValueError("Unknown geometry")
        if dim <= 0 or hidden_dim <= 0:
            raise ValueError("Dimensions must be positive")
        self.mode = mode
        self.dim = dim
        self.sequence_message = nn.Sequential(
            nn.Linear(dim * 2, hidden_dim, bias=False),
            nn.GELU(),
            nn.Linear(hidden_dim, dim, bias=False),
        )
        self.sequence_gate = nn.Parameter(torch.zeros(()))
        edge_dim = 33 if geometry == "frames" else 16
        self.pose_message = CrossInterfaceAdapter(
            dim, edge_dim=edge_dim, hidden_dim=hidden_dim, attention="gatv2"
        )
        self.intra_message = CrossInterfaceAdapter(
            dim, edge_dim=edge_dim, hidden_dim=hidden_dim, attention="gatv2"
        )
        # The InterfaceESM wrapper checks this contract before the forward.
        self.query = self.pose_message.query

    def forward(self, binder: Tensor, target: Tensor, graphs: GraphPair) -> Tensor:
        graphs.validate()
        if binder.ndim != 2 or binder.shape != (graphs.n_binder, self.dim):
            raise ValueError("Binder states do not match graph and model")
        if target.ndim != 2 or target.shape != (graphs.n_target, self.dim):
            raise ValueError("Target states do not match graph and model")
        if binder.device != target.device:
            raise ValueError("Target and binder must share a device")
        result = binder
        if self.mode in {"sequence", "joint"}:
            # Empty target chains have no sensible pooled sequence context.
            if target.shape[0] == 0:
                raise ValueError("Sequence channel requires a target residue")
            pooled = target.mean(dim=0).expand_as(binder)
            message = self.sequence_message(torch.cat((binder, pooled), dim=-1))
            result = result + self.sequence_gate.tanh() * message
        if self.mode in {"pose", "joint"}:
            # Remove target sequence values; coordinates live only in the graph.
            no_target_sequence = torch.zeros_like(target)
            result = result + (
                self.pose_message(binder, no_target_sequence, graphs.cross) - binder
            )
        if self.mode in {"intra", "joint"}:
            result = result + (
                self.intra_message(binder, binder, graphs.intra) - binder
            )
        return result
