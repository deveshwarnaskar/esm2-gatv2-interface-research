"""Matched target-pose interventions for inverse-folding baselines.

This module contains no new model. It measures how much a supplied target/pose
changes binder residue probabilities relative to a strict binder-only condition.
The same binder labels and design mask are used for all conditions.
"""
from dataclasses import dataclass
import torch
from .baselines import AA_ORDER


@dataclass(frozen=True)
class InterventionResult:
    positions: torch.Tensor
    native_index: torch.Tensor
    log_p_base_native: torch.Tensor
    log_p_native_pose_native: torch.Tensor
    log_p_wrong_pose_native: torch.Tensor
    delta_plus: torch.Tensor
    delta_minus: torch.Tensor
    delta_pose: torch.Tensor


def _validate_pair(native_pair, wrong_pair, binder_mask):
    nb = len(native_pair.binder.sequence)
    if binder_mask.dtype != torch.bool or binder_mask.shape != (nb,) or not binder_mask.any():
        raise ValueError("Nonempty boolean binder mask required")
    if native_pair.target.sequence != wrong_pair.target.sequence:
        raise ValueError("Target sequence changed across intervention")
    if native_pair.binder.sequence != wrong_pair.binder.sequence:
        raise ValueError("Binder sequence changed across intervention")
    if native_pair.binder.residue_ids != wrong_pair.binder.residue_ids:
        raise ValueError("Binder residue mapping changed across intervention")
    if not torch.equal(native_pair.binder.atom_mask, wrong_pair.binder.atom_mask):
        raise ValueError("Binder atom mask changed across intervention")
    if not torch.allclose(native_pair.binder.backbone, wrong_pair.binder.backbone, atol=1e-5, rtol=0):
        raise ValueError("Binder backbone changed across intervention")
    if native_pair.target.residue_ids != wrong_pair.target.residue_ids:
        raise ValueError("Target residue mapping changed across intervention")
    if not torch.equal(native_pair.target.atom_mask, wrong_pair.target.atom_mask):
        raise ValueError("Target atom mask changed across intervention")


def _native_indices(pair, binder_mask, device):
    indices = torch.tensor([AA_ORDER.index(a) for a in pair.binder.sequence], device=device)
    return indices[binder_mask.to(device)]


def score_target_pose_intervention(runner, native_pair, wrong_pair, binder_mask):
    """Score binder-only, native-pose and wrong-pose conditions with identical masks.

    ``runner`` must accept ``runner(pair, binder_mask, include_target=bool)`` and
    return normalized log probabilities [M,20] for the queried binder positions.
    """
    _validate_pair(native_pair, wrong_pair, binder_mask)
    base = runner(native_pair, binder_mask, include_target=False)
    native = runner(native_pair, binder_mask, include_target=True)
    wrong = runner(wrong_pair, binder_mask, include_target=True)
    if base.shape != native.shape or base.shape != wrong.shape or base.ndim != 2 or base.shape[1] != 20:
        raise ValueError("Intervention runner must return matched [M,20] log probabilities")
    if not (torch.isfinite(base).all() and torch.isfinite(native).all() and torch.isfinite(wrong).all()):
        raise ValueError("Non-finite intervention probabilities")
    device = base.device
    native_index = _native_indices(native_pair, binder_mask, device)
    rows = torch.arange(len(native_index), device=device)
    lp0 = base[rows, native_index]
    lpp = native[rows, native_index]
    lpm = wrong[rows, native_index]
    dplus = lpp - lp0
    dminus = lpm - lp0
    positions = binder_mask.nonzero().flatten().to(device)
    return InterventionResult(positions, native_index, lp0, lpp, lpm,
                              dplus, dminus, dplus - dminus)
