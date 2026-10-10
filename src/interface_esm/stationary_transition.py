from __future__ import annotations

import torch
from torch import Tensor


def transition_kernel(log_p0: Tensor, q: Tensor) -> Tensor:
    """Build the row-stochastic target-conditioned amino-acid transition kernel.

    Args:
        log_p0: (..., 20) log structural-prior probabilities/logits.
        q: (..., 20, 20) ordered transition scores q(w -> m).

    Returns:
        (..., 20, 20) row-stochastic kernel K(m | w).
    """
    if log_p0.shape[-1] != 20:
        raise ValueError("log_p0 must have 20 amino-acid states")
    if q.shape[-2:] != (20, 20):
        raise ValueError("q must end in (20, 20)")
    if q.shape[:-2] != log_p0.shape[:-1]:
        raise ValueError("q and log_p0 batch shapes must match")
    logits = q + log_p0.unsqueeze(-2)
    return torch.softmax(logits, dim=-1)


def stationary_distribution(
    log_p0: Tensor,
    q: Tensor,
    *,
    tol: float = 1e-8,
    max_iter: int = 100,
) -> Tensor:
    """Convert ordered mutation scores into the normalized 20-AA design head.

    Power iteration starts from P0 and differentiates through the iterations.
    A RuntimeError is raised if the frozen convergence criterion is not reached.
    """
    if tol <= 0:
        raise ValueError("tol must be positive")
    if max_iter < 1:
        raise ValueError("max_iter must be >= 1")

    kernel = transition_kernel(log_p0, q)
    pi = torch.softmax(log_p0, dim=-1)
    converged = False
    for _ in range(max_iter):
        nxt = torch.einsum("...w,...wm->...m", pi, kernel)
        if torch.max(torch.abs(nxt - pi)).detach().item() < tol:
            pi = nxt
            converged = True
            break
        pi = nxt

    if not converged:
        raise RuntimeError(
            f"stationary distribution did not converge within {max_iter} iterations"
        )
    return pi / pi.sum(dim=-1, keepdim=True)


def mutation_log_odds(pi: Tensor, wild_type: Tensor, mutant: Tensor) -> Tensor:
    """Return log pi(mutant) - log pi(wild_type) for indexed substitutions."""
    if pi.shape[-1] != 20:
        raise ValueError("pi must have 20 amino-acid states")
    log_pi = torch.log(pi.clamp_min(torch.finfo(pi.dtype).tiny))
    w = torch.gather(log_pi, -1, wild_type.unsqueeze(-1)).squeeze(-1)
    m = torch.gather(log_pi, -1, mutant.unsqueeze(-1)).squeeze(-1)
    return m - w
