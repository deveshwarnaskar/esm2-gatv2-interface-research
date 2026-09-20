"""Masked-residue objectives: labels stay outside the model.

Prerequisites: categorical probabilities, negative log likelihood and train/test
leakage. ESM-2 uses masked language modeling (Lin et al., Science 2023):
https://github.com/facebookresearch/esm . A sum of masked log probabilities is
NOT a normalized joint sequence likelihood and is NOT binding free energy.
"""

import torch
from torch import Tensor
from torch.nn import functional as F


def mask_residues(tokens: Tensor, residue_mask: Tensor, mask_idx: int) -> Tensor:
    """Copy [1,N+2] tokens and replace selected residue positions by MASK.

    residue_mask is boolean [N], excluding BOS/EOS. Use the returned tokens for
    every binder computation, including any graph node features. Never cache
    unmasked binder embeddings for a masked-residue benchmark.
    """
    if tokens.ndim != 2 or tokens.shape[0] != 1:
        raise ValueError("Expected one chain")
    if residue_mask.dtype != torch.bool or residue_mask.shape != (tokens.shape[1] - 2,):
        raise ValueError("residue_mask must be boolean [N]")
    if not residue_mask.any():
        raise ValueError("Select at least one residue")
    masked = tokens.clone()
    masked[0, 1:-1] = torch.where(residue_mask, mask_idx, tokens[0, 1:-1])
    return masked


def masked_loss(logits: Tensor, labels: Tensor, residue_mask: Tensor) -> Tensor:
    """Mean full-vocabulary cross entropy only at the selected binder residues.

    Full ESM vocabulary normalization is retained for MLM loss. For cross-model
    comparisons use the canonical-20 contract in baselines.py consistently.
    """
    if logits.ndim != 3 or logits.shape[:2] != labels.shape or labels.shape[0] != 1:
        raise ValueError("Logits and labels must describe one identical token sequence")
    if residue_mask.dtype != torch.bool or residue_mask.shape != (labels.shape[1] - 2,):
        raise ValueError("residue_mask must be boolean [N]")
    if not residue_mask.any():
        raise ValueError("An empty evaluation/training mask has no defined mean loss")
    return F.cross_entropy(logits[0, 1:-1][residue_mask], labels[0, 1:-1][residue_mask])
