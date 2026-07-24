"""Population-ω consumption in the hierarchical runner.

``_population_sigma_map`` reads the submodel `population` block into the level-4
(data) input of the layered ω source, and ``_population_prior_cov``'s
``omega_rescale`` carries the resulting ω into the population-prior metric that
defines the reparameterized eigen-directions.

The old ``_population_omega_override`` (a HARD swap of the ω center for the
population-scale spread) is gone: a population SD from a handful of donors is itself
uncertain, so it now shrinks toward the class prior by its n rather than replacing it.
That shrinkage is covered in ``tests/test_omega_prior.py``.
"""

import numpy as np
import pytest
import torch

from workflows.hierarchical_runner import (
    _population_sigma_map,
    _population_prior_cov,
)
from workflows.omega_prior import OMEGA_GLOBAL_DEFAULT, build_omega_center


class _FixedStdPrior:
    """Stub log-prior whose per-column std is set explicitly."""

    def __init__(self, sigmas, seed=0):
        self._sigmas = np.asarray(sigmas, dtype=np.float64)
        self._rng = np.random.default_rng(seed)

    def sample(self, shape):
        n = int(shape[0])
        draws = self._rng.standard_normal((n, len(self._sigmas))) * self._sigmas
        return torch.as_tensor(draws)


def test_population_sigma_map_reads_the_block():
    pop_prior = _FixedStdPrior([0.80, 0.15])
    got = _population_sigma_map(pop_prior, ["k_a", "k_c"], n_draws=40_000, seed=3)
    assert set(got) == {"k_a", "k_c"}
    assert got["k_a"] == pytest.approx(0.80, rel=0.05)
    assert got["k_c"] == pytest.approx(0.15, rel=0.05)


def test_population_sigma_map_empty_without_block():
    assert _population_sigma_map(None, None, seed=1) == {}
    assert _population_sigma_map(None, [], seed=1) == {}


def test_population_data_pulls_omega_off_the_default(tmp_path):
    """End-to-end: a population block moves ω, and a param without one does not."""
    names = ["k_a", "k_b"]
    pop_prior = _FixedStdPrior([0.80])
    pop_sigma = _population_sigma_map(pop_prior, ["k_a"], n_draws=40_000, seed=3)
    omega, prov = build_omega_center(
        names,
        overrides_path=tmp_path / "absent.csv",
        population_sigma=pop_sigma,
        population_n={"k_a": 40},
    )
    # k_a pulled toward its (wide) data; k_b untouched on the global default.
    assert prov[0].level == "data_shrunk"
    assert OMEGA_GLOBAL_DEFAULT < omega[0] < 0.80
    assert prov[1].level == "global_default"
    assert omega[1] == pytest.approx(OMEGA_GLOBAL_DEFAULT)


def test_population_prior_cov_rescale_inflates_marginal():
    """The ω override (omega_rescale) scales the population-prior metric: doubling a
    parameter's deviation ~quadruples its variance in Γ, leaving the other alone."""
    prior = _FixedStdPrior([0.3, 0.3], seed=5)
    base = _population_prior_cov(prior, np.array([1.0, 1.0]), n_draws=60_000, seed=5)
    rescaled = _population_prior_cov(prior, np.array([2.0, 1.0]), n_draws=60_000, seed=5)
    # Variance scales by rescale^2: param 0 ~4x, param 1 unchanged (independent draws).
    assert rescaled[0, 0] / base[0, 0] == pytest.approx(4.0, rel=0.05)
    assert rescaled[1, 1] / base[1, 1] == pytest.approx(1.0, rel=0.05)
