"""Geometry-only selection and canonicalization for Dockground pose interventions.

No model score enters this module. The selection rule is fixed from physical
and contact-matching quantities before inverse-folding probabilities are read.
"""
from __future__ import annotations

from dataclasses import dataclass, replace
import math

import torch
from torch import Tensor


@dataclass(frozen=True)
class PoseGeometry:
    model_index_1based: int
    rigid_fit_rmsd: float
    ligand_ca_rmsd: float
    minimum_heavy_distance: float
    target_interface_residues: int
    binder_interface_residues: int
    ca_contact_pairs: int
    normalized_interface_mismatch: float


def kabsch_row_transform(moving: Tensor, fixed: Tensor) -> tuple[Tensor, Tensor, float]:
    """Return R,t with moving @ R + t ~= fixed for matching row-vector atoms."""
    if moving.shape != fixed.shape or moving.ndim != 2 or moving.shape[1] != 3:
        raise ValueError("Kabsch inputs must have identical [N,3] shape")
    if moving.shape[0] < 3 or not (torch.isfinite(moving).all() and torch.isfinite(fixed).all()):
        raise ValueError("Kabsch requires at least three finite matching atoms")
    dtype = torch.float64
    x = moving.to(dtype)
    y = fixed.to(dtype)
    xc = x.mean(0)
    yc = y.mean(0)
    u, _, vh = torch.linalg.svd((x - xc).T @ (y - yc))
    rotation = u @ vh
    if torch.linalg.det(rotation) < 0:
        u = u.clone()
        u[:, -1] *= -1
        rotation = u @ vh
    translation = yc - xc @ rotation
    fitted = x @ rotation + translation
    rmsd = torch.sqrt(((fitted - y) ** 2).sum(-1).mean()).item()
    return rotation, translation, float(rmsd)


def interface_stats(target_ca: Tensor, binder_ca: Tensor, cutoff: float = 8.0) -> tuple[int, int, int]:
    if cutoff <= 0 or target_ca.ndim != 2 or binder_ca.ndim != 2:
        raise ValueError("positive cutoff and [N,3] CA arrays required")
    if target_ca.shape[1:] != (3,) or binder_ca.shape[1:] != (3,):
        raise ValueError("CA arrays must have shape [N,3]")
    distances = torch.cdist(target_ca.float(), binder_ca.float())
    contacts = distances < cutoff
    return (int(contacts.any(1).sum()), int(contacts.any(0).sum()), int(contacts.sum()))


def minimum_pair_distance(a: Tensor, b: Tensor, chunk: int = 256) -> float:
    if a.ndim != 2 or b.ndim != 2 or a.shape[1:] != (3,) or b.shape[1:] != (3,):
        raise ValueError("atom arrays must have shape [N,3]")
    if not len(a) or not len(b):
        raise ValueError("atom arrays may not be empty")
    result = float("inf")
    for start in range(0, len(a), chunk):
        value = torch.cdist(a[start:start + chunk].float(), b.float()).min().item()
        result = min(result, value)
    return result


def _count_bounds(reference: int, fraction_low: float, fraction_high: float,
                  absolute_min: int) -> tuple[int, int]:
    return (max(absolute_min, math.ceil(fraction_low * reference)),
            max(absolute_min, math.floor(fraction_high * reference)))


def select_wrong_pose(target_heavy: Tensor, target_ca: Tensor,
                      reference_ligand_heavy: Tensor, reference_ligand_ca: Tensor,
                      candidates: list[tuple[int, Tensor, Tensor]], *,
                      interface_cutoff: float = 8.0, minimum_ligand_rmsd: float = 10.0,
                      minimum_heavy_distance: float = 1.5, rigid_fit_tolerance: float = 0.01,
                      interface_fraction_low: float = 0.5,
                      interface_fraction_high: float = 1.5,
                      minimum_interface_residues: int = 5) -> PoseGeometry:
    """Choose a physically credible wrong pose without reading any model output."""
    reference = interface_stats(target_ca, reference_ligand_ca, interface_cutoff)
    if min(reference[:2]) < minimum_interface_residues:
        raise ValueError("reference pose has too few interface residues")
    t_bounds = _count_bounds(reference[0], interface_fraction_low,
                             interface_fraction_high, minimum_interface_residues)
    b_bounds = _count_bounds(reference[1], interface_fraction_low,
                             interface_fraction_high, minimum_interface_residues)
    c_bounds = _count_bounds(reference[2], interface_fraction_low,
                             interface_fraction_high, minimum_interface_residues)

    eligible: list[PoseGeometry] = []
    for model_index, heavy, ca in candidates:
        if heavy.shape != reference_ligand_heavy.shape or ca.shape != reference_ligand_ca.shape:
            continue
        _, _, rigid_rmsd = kabsch_row_transform(heavy, reference_ligand_heavy)
        ligand_rmsd = torch.sqrt(((ca.float() - reference_ligand_ca.float()) ** 2)
                                 .sum(-1).mean()).item()
        min_distance = minimum_pair_distance(target_heavy, heavy)
        stats = interface_stats(target_ca, ca, interface_cutoff)
        if rigid_rmsd > rigid_fit_tolerance or ligand_rmsd < minimum_ligand_rmsd:
            continue
        if min_distance < minimum_heavy_distance:
            continue
        if not (t_bounds[0] <= stats[0] <= t_bounds[1]
                and b_bounds[0] <= stats[1] <= b_bounds[1]
                and c_bounds[0] <= stats[2] <= c_bounds[1]):
            continue
        mismatch = sum(abs(value - ref) / max(ref, 1)
                       for value, ref in zip(stats, reference))
        eligible.append(PoseGeometry(
            int(model_index), rigid_rmsd, float(ligand_rmsd), min_distance,
            stats[0], stats[1], stats[2], float(mismatch)))
    if not eligible:
        raise ValueError("no wrong pose passed frozen geometry gates")
    return min(eligible, key=lambda p: (p.normalized_interface_mismatch,
                                        p.model_index_1based))


def canonicalize_wrong_target(target_chain, wrong_ligand_heavy: Tensor,
                              reference_ligand_heavy: Tensor):
    """Keep reference ligand fixed and move the target by the equivalent rigid transform."""
    rotation, translation, rmsd = kabsch_row_transform(
        wrong_ligand_heavy, reference_ligand_heavy)
    xyz = target_chain.backbone.clone()
    valid = target_chain.atom_mask
    moved = xyz[valid].to(torch.float64) @ rotation + translation
    xyz[valid] = moved.to(xyz.dtype)
    updates = {"backbone": xyz}
    if hasattr(target_chain, "backbone4") and hasattr(target_chain, "atom4_mask"):
        xyz4 = target_chain.backbone4.clone()
        valid4 = target_chain.atom4_mask
        moved4 = xyz4[valid4].to(torch.float64) @ rotation + translation
        xyz4[valid4] = moved4.to(xyz4.dtype)
        updates["backbone4"] = xyz4
    result = replace(target_chain, **updates)
    result.validate()
    return result, float(rmsd), rotation, translation
