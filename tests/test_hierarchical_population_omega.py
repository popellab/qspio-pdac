"""Population-ω override in the hierarchical runner (Option A consumption).

Covers ``_population_omega_override`` (swap center-scale ω for population-scale
spread where a population block exists) and ``_sigma_u_prior_from_prior``'s
``sigma_rescale`` (carry that override into the reparameterized eigen-directions).
"""

import numpy as np
import torch

from workflows.hierarchical_runner import (
    _population_omega_override,
    _sigma_u_prior_from_prior,
)


class _FixedStdPrior:
    """Stub log-prior whose per-column std is set explicitly."""

    def __init__(self, sigmas, seed=0):
        self._sigmas = np.asarray(sigmas, dtype=np.float64)
        self._rng = np.random.default_rng(seed)

    def sample(self, shape):
        n = int(shape[0])
        draws = self._rng.standard_normal((n, len(self._sigmas))) * self._sigmas
        return torch.as_tensor(draws)


def test_population_omega_override_swaps_where_present():
    names = ["k_a", "k_b", "k_c"]
    center = np.array([0.30, 0.30, 0.30])
    # population block only covers k_a (wide) and k_c (narrower than center).
    pop_prior = _FixedStdPrior([0.80, 0.15])
    new_sigma, rescale, n_over = _population_omega_override(
        center, names, pop_prior, ["k_a", "k_c"], n_draws=40_000, seed=3
    )
    assert n_over == 2
    # k_a widened, k_c narrowed, k_b (no population block) unchanged.
    assert new_sigma[0] > 0.7 and rescale[0] > 2.0
    assert new_sigma[1] == center[1] and rescale[1] == 1.0
    assert new_sigma[2] < 0.2 and rescale[2] < 1.0


def test_population_omega_override_noop_without_block():
    names = ["k_a", "k_b"]
    center = np.array([0.4, 0.5])
    new_sigma, rescale, n_over = _population_omega_override(
        center, names, None, None, seed=1
    )
    assert n_over == 0
    assert np.allclose(new_sigma, center)
    assert np.allclose(rescale, 1.0)


def test_sigma_u_prior_rescale_inflates_direction():
    # Two independent params, eigenbasis = identity → σ_u,k == per-param spread.
    prior = _FixedStdPrior([0.3, 0.3], seed=5)
    V = np.eye(2)
    base = _sigma_u_prior_from_prior(prior, V, n_draws=40_000, seed=5)
    rescaled = _sigma_u_prior_from_prior(
        prior, V, n_draws=40_000, seed=5, sigma_rescale=np.array([2.0, 1.0])
    )
    # First direction ~doubled, second ~unchanged (independent draws → ~2%).
    assert abs(rescaled[0] / base[0] - 2.0) < 0.05
    assert abs(rescaled[1] / base[1] - 1.0) < 0.05
