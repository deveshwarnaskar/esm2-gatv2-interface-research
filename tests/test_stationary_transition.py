import torch

from interface_esm.stationary_transition import (
    mutation_log_odds,
    stationary_distribution,
    transition_kernel,
)


def test_zero_transition_recovers_structural_prior():
    torch.manual_seed(1)
    log_p0 = torch.randn(8, 20, dtype=torch.float64)
    q = torch.zeros(8, 20, 20, dtype=torch.float64)
    pi = stationary_distribution(log_p0, q)
    expected = torch.softmax(log_p0, dim=-1)
    assert torch.max(torch.abs(pi - expected)).item() <= 1e-12


def test_row_scalar_is_exactly_invisible():
    torch.manual_seed(2)
    log_p0 = torch.randn(4, 20, dtype=torch.float64)
    q = 0.05 * torch.randn(4, 20, 20, dtype=torch.float64)
    row_shift = torch.randn(4, 20, 1, dtype=torch.float64)
    k0 = transition_kernel(log_p0, q)
    k1 = transition_kernel(log_p0, q + row_shift)
    assert torch.max(torch.abs(k0 - k1)).item() <= 1e-12


def test_target_independent_transition_gives_identical_target_distributions():
    torch.manual_seed(3)
    log_p0 = torch.randn(20, dtype=torch.float64)
    q = 0.02 * torch.randn(20, 20, dtype=torch.float64)
    log_p0_t = log_p0.repeat(5, 1)
    q_t = q.repeat(5, 1, 1)
    pi = stationary_distribution(log_p0_t, q_t)
    assert torch.max(torch.abs(pi - pi[0])).item() <= 1e-12


def test_mutation_log_odds_matches_manual_ratio():
    torch.manual_seed(4)
    log_p0 = torch.randn(6, 20, dtype=torch.float64)
    q = 0.02 * torch.randn(6, 20, 20, dtype=torch.float64)
    pi = stationary_distribution(log_p0, q)
    w = torch.tensor([0, 1, 2, 3, 4, 5])
    m = torch.tensor([6, 7, 8, 9, 10, 11])
    got = mutation_log_odds(pi, w, m)
    expected = torch.log(pi[torch.arange(6), m]) - torch.log(pi[torch.arange(6), w])
    assert torch.max(torch.abs(got - expected)).item() <= 1e-12


def test_target_signal_gradient_flows_through_final_stationary_distribution():
    torch.manual_seed(5)
    log_p0 = torch.randn(3, 20, dtype=torch.float64)
    q = (0.01 * torch.randn(3, 20, 20, dtype=torch.float64)).requires_grad_()
    pi = stationary_distribution(log_p0, q)
    w = torch.tensor([0, 1, 2])
    m = torch.tensor([3, 4, 5])
    loss = mutation_log_odds(pi, w, m).sum()
    loss.backward()
    assert q.grad is not None
    assert torch.isfinite(q.grad).all()
    assert torch.linalg.vector_norm(q.grad).item() > 0
