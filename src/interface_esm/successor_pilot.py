"""Frozen helpers for the bounded counterfactual successor mechanism pilot.

These utilities contain no data selection and no architecture search. They
implement the predeclared target-identity null, design-position graph mapping,
and fixed pilot losses from the 2026-10-05 implementation freeze.
"""
from __future__ import annotations

from dataclasses import dataclass
import hashlib

import torch
from torch import Tensor
from torch.nn import functional as F

from .baselines import AA_ORDER
from .counterfactual_residual import (
    counterfactual_margin_loss,
    native_log_utility,
)
from .graph import InterfaceGraph, build_interface_graph

TARGET_NULL_SEED = "dockground-target-null-v1"


def target_one_hot(sequence: str, *, device=None, dtype=torch.float32) -> Tensor:
    """Canonical 20-way target identity features in repository AA order."""
    if not sequence or any(aa not in AA_ORDER for aa in sequence):
        raise ValueError("nonempty canonical target sequence required")
    tokens = torch.tensor([AA_ORDER.index(aa) for aa in sequence], device=device)
    return F.one_hot(tokens, num_classes=20).to(dtype=dtype)


def deterministic_target_null(sequence: str, example_id: str) -> str:
    """Length/composition-preserving deterministic residue-identity permutation."""
    if not sequence or any(aa not in AA_ORDER for aa in sequence):
        raise ValueError("nonempty canonical target sequence required")
    if not example_id:
        raise ValueError("nonempty example_id required")
    order = sorted(
        range(len(sequence)),
        key=lambda i: hashlib.sha256(
            f"{TARGET_NULL_SEED}|{example_id}|{i}".encode()).hexdigest(),
    )
    permuted = "".join(sequence[i] for i in order)
    if len(sequence) > 1 and permuted == sequence:
        permuted = permuted[1:] + permuted[:1]
    return permuted


def build_design_graph(target_ca: Tensor, binder_ca: Tensor,
                       design_positions: Tensor, *, cutoff: float = 8.0,
                       n_rbf: int = 16) -> InterfaceGraph:
    """Target -> frozen binder-design-position graph with receiver reindexing."""
    if design_positions.dtype != torch.long or design_positions.ndim != 1:
        raise ValueError("design_positions must be long [N_design]")
    if design_positions.numel() < 1:
        raise ValueError("at least one design position required")
    if design_positions.min() < 0 or design_positions.max() >= binder_ca.shape[0]:
        raise ValueError("design position outside binder coordinates")
    if torch.unique(design_positions).numel() != design_positions.numel():
        raise ValueError("design positions must be unique")
    return build_interface_graph(
        target_ca,
        binder_ca[design_positions],
        cutoff=cutoff,
        n_rbf=n_rbf,
    )


def target_identity_margin_loss(base_logits: Tensor, native_conditioned: Tensor,
                                null_conditioned: Tensor, native_tokens: Tensor,
                                margin: float = 0.1) -> Tensor:
    """Require native target identity to contribute more than the frozen null."""
    if margin < 0:
        raise ValueError("margin must be nonnegative")
    u_native = native_log_utility(base_logits, native_conditioned, native_tokens)
    u_null = native_log_utility(base_logits, null_conditioned, native_tokens)
    return F.relu(margin - u_native + u_null).mean()


@dataclass(frozen=True)
class PilotLoss:
    total: Tensor
    native_ce: Tensor
    counterfactual: Tensor
    target_identity: Tensor
    native_utility: Tensor
    wrong_utility: Tensor
    null_utility: Tensor


def mechanism_pilot_loss(base_logits: Tensor, native_conditioned: Tensor,
                         wrong_conditioned: Tensor, null_conditioned: Tensor,
                         native_tokens: Tensor, *, beta_counterfactual: float,
                         native_weight: float = 1.0,
                         pose_margin: float = 0.2,
                         target_identity_weight: float = 0.5,
                         target_identity_margin: float = 0.1) -> PilotLoss:
    """Frozen V0 objective on the predeclared design positions only."""
    if beta_counterfactual < 0 or native_weight < 0 or target_identity_weight < 0:
        raise ValueError("loss weights must be nonnegative")
    for conditioned in (native_conditioned, wrong_conditioned, null_conditioned):
        if conditioned.shape != base_logits.shape:
            raise ValueError("all conditioned logits must match base logits")
    if native_tokens.dtype != torch.long or native_tokens.shape != base_logits.shape[:1]:
        raise ValueError("native_tokens must be long [N_design]")

    u_native = native_log_utility(base_logits, native_conditioned, native_tokens)
    u_wrong = native_log_utility(base_logits, wrong_conditioned, native_tokens)
    u_null = native_log_utility(base_logits, null_conditioned, native_tokens)
    interface = torch.ones_like(native_tokens, dtype=torch.bool)
    native_ce = F.cross_entropy(native_conditioned, native_tokens)
    cf = counterfactual_margin_loss(
        u_native, u_wrong, interface, margin=pose_margin)
    target_id = F.relu(target_identity_margin - u_native + u_null).mean()
    total = native_weight * native_ce + beta_counterfactual * cf + target_identity_weight * target_id
    return PilotLoss(total, native_ce, cf, target_id, u_native, u_wrong, u_null)
