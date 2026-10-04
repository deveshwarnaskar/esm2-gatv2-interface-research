"""Matched target-pose interventions for inverse-folding baselines.

This module contains no new model. It measures how much a supplied target/pose
changes binder residue probabilities relative to a strict binder-only condition.
The same target identity/conformer, binder labels/backbone, metadata and design
mask are used for all conditions; only the target's rigid pose may change.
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
    """Enforce a strict same-complex intervention with target rigid motion only."""
    native_pair.target.validate()
    native_pair.binder.validate()
    wrong_pair.target.validate()
    wrong_pair.binder.validate()

    nb = len(native_pair.binder.sequence)
    if binder_mask.dtype != torch.bool or binder_mask.shape != (nb,) or not binder_mask.any():
        raise ValueError("Nonempty boolean binder mask required")

    for field in ("example_id", "pdb_id", "split", "cluster_id"):
        if getattr(native_pair, field) != getattr(wrong_pair, field):
            raise ValueError(f"Pair metadata changed across intervention: {field}")

    if native_pair.target.sequence != wrong_pair.target.sequence:
        raise ValueError("Target sequence changed across intervention")
    if native_pair.binder.sequence != wrong_pair.binder.sequence:
        raise ValueError("Binder sequence changed across intervention")
    if native_pair.binder.residue_ids != wrong_pair.binder.residue_ids:
        raise ValueError("Binder residue mapping changed across intervention")
    if not torch.equal(native_pair.binder.atom_mask, wrong_pair.binder.atom_mask):
        raise ValueError("Binder atom mask changed across intervention")
    if not torch.allclose(native_pair.binder.backbone, wrong_pair.binder.backbone,
                          atol=1e-5, rtol=0):
        raise ValueError("Binder backbone changed across intervention")
    if native_pair.target.residue_ids != wrong_pair.target.residue_ids:
        raise ValueError("Target residue mapping changed across intervention")
    if not torch.equal(native_pair.target.atom_mask, wrong_pair.target.atom_mask):
        raise ValueError("Target atom mask changed across intervention")

    has_full_native = hasattr(native_pair.target, "backbone4") and hasattr(native_pair.target, "atom4_mask")
    has_full_wrong = hasattr(wrong_pair.target, "backbone4") and hasattr(wrong_pair.target, "atom4_mask")
    if has_full_native != has_full_wrong:
        raise ValueError("Full target backbone availability changed across intervention")
    if has_full_native:
        if not torch.equal(native_pair.target.atom4_mask, wrong_pair.target.atom4_mask):
            raise ValueError("Full target atom mask changed across intervention")
        valid4 = native_pair.target.atom4_mask
        native4 = native_pair.target.backbone4[valid4].double()
        wrong4 = wrong_pair.target.backbone4[valid4].double()
        if native4.shape[0] >= 2 and not torch.allclose(
                torch.pdist(native4), torch.pdist(wrong4), atol=5e-3, rtol=2e-5):
            raise ValueError("Full target internal geometry changed across intervention")

    has_full_binder_native = hasattr(native_pair.binder, "backbone4") and hasattr(native_pair.binder, "atom4_mask")
    has_full_binder_wrong = hasattr(wrong_pair.binder, "backbone4") and hasattr(wrong_pair.binder, "atom4_mask")
    if has_full_binder_native != has_full_binder_wrong:
        raise ValueError("Full binder backbone availability changed across intervention")
    if has_full_binder_native:
        if not torch.equal(native_pair.binder.atom4_mask, wrong_pair.binder.atom4_mask):
            raise ValueError("Full binder atom mask changed across intervention")
        if not torch.allclose(native_pair.binder.backbone4, wrong_pair.binder.backbone4,
                              atol=1e-5, rtol=0):
            raise ValueError("Full binder backbone changed across intervention")

    # The scientific intervention changes relative pose, not target conformation.
    # Compare every available target backbone atom through rotation/translation-
    # invariant pairwise distances. A few milliangstroms of text-file rounding
    # are tolerated, but flexible/deformed targets are rejected.
    valid = native_pair.target.atom_mask
    native_xyz = native_pair.target.backbone[valid].double()
    wrong_xyz = wrong_pair.target.backbone[valid].double()
    if native_xyz.shape != wrong_xyz.shape:
        raise ValueError("Target coordinate mapping changed across intervention")
    if torch.allclose(native_xyz, wrong_xyz, atol=1e-5, rtol=0):
        raise ValueError("Target pose did not change across intervention")
    if native_xyz.shape[0] >= 2:
        native_dist = torch.pdist(native_xyz)
        wrong_dist = torch.pdist(wrong_xyz)
        if not torch.allclose(native_dist, wrong_dist, atol=5e-3, rtol=2e-5):
            raise ValueError("Target internal geometry changed across intervention")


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
    expected_rows = int(binder_mask.sum().item())
    if (base.shape != native.shape or base.shape != wrong.shape or base.ndim != 2
            or base.shape != (expected_rows, 20)):
        raise ValueError(
            "Intervention runner must return exactly M matched [M,20] log probabilities")
    if not (torch.isfinite(base).all() and torch.isfinite(native).all()
            and torch.isfinite(wrong).all()):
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
