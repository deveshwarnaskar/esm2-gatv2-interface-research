from __future__ import annotations

import torch
from torch import Tensor


def zero_diagonal(q: Tensor) -> Tensor:
    """Fix the self-transition gauge q(w->w)=0 for a (...,20,20) field."""
    if q.shape[-2:] != (20, 20):
        raise ValueError("q must end in (20, 20)")
    eye = torch.eye(20, dtype=torch.bool, device=q.device)
    return q.masked_fill(eye, 0.0)


def reference_conditioned_kernel(log_p0: Tensor, q: Tensor) -> Tensor:
    """Return K(a | w,B,T)=softmax_a(log P0(a|B)+q(w->a|B,T))."""
    if log_p0.shape[-1] != 20:
        raise ValueError("log_p0 must have 20 amino-acid states")
    if q.shape[-2:] != (20, 20):
        raise ValueError("q must end in (20, 20)")
    if q.shape[:-2] != log_p0.shape[:-1]:
        raise ValueError("q and log_p0 batch shapes must match")
    q0 = zero_diagonal(q)
    return torch.softmax(log_p0.unsqueeze(-2) + q0, dim=-1)


def mutation_log_odds(
    kernel: Tensor,
    wild_type: Tensor,
    mutant: Tensor,
) -> Tensor:
    """Log odds of mutating w->m versus staying at w under row w of K."""
    if kernel.shape[-2:] != (20, 20):
        raise ValueError("kernel must end in (20, 20)")
    row_index = wild_type.unsqueeze(-1).unsqueeze(-1).expand(*wild_type.shape, 1, 20)
    row = torch.gather(kernel, -2, row_index).squeeze(-2)
    log_row = torch.log(row.clamp_min(torch.finfo(row.dtype).tiny))
    stay = torch.gather(log_row, -1, wild_type.unsqueeze(-1)).squeeze(-1)
    mut = torch.gather(log_row, -1, mutant.unsqueeze(-1)).squeeze(-1)
    return mut - stay


def directed_score(q: Tensor, wild_type: Tensor, mutant: Tensor) -> Tensor:
    """Gather the gauge-fixed directed score q(w->m)."""
    q0 = zero_diagonal(q)
    row_index = wild_type.unsqueeze(-1).unsqueeze(-1).expand(*wild_type.shape, 1, 20)
    row = torch.gather(q0, -2, row_index).squeeze(-2)
    return torch.gather(row, -1, mutant.unsqueeze(-1)).squeeze(-1)
