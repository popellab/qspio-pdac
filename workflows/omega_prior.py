"""pdac population-spread (omega) prior config.

The layering algorithm (global -> role -> explicit -> data-shrunk-by-n) lives in
:mod:`qsp_inference.targets.omega` -- the prior half of the maple target-data
contract. This module holds pdac's project inputs to it (the role map, the
overrides CSV, the submodel-target dir) and binds them into the generic builder.

omega is BETWEEN-PATIENT variability; it must not be read off a flat prior's
marginal width (that is uncertainty about a population CENTER). See the generic
module and notes/calibration/unit_panel_spread_design.md 6.1.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

from qsp_inference.targets import OmegaEntry, write_provenance
from qsp_inference.targets.omega import (
    build_omega_center as _build_omega_center,
    load_omega_overrides as _load_omega_overrides,
    load_population_n as _load_population_n,
)

DEFAULT_SUBMODEL_TARGETS_DIR = "calibration_targets/submodel_targets"

__all__ = [
    "OMEGA_GLOBAL_DEFAULT",
    "ROLE_OMEGA",
    "CLASS_PRIOR_TAU",
    "DEFAULT_OMEGA_CSV",
    "OmegaEntry",
    "load_omega_overrides",
    "load_population_n",
    "build_omega_center",
    "write_provenance",
]

# ~36% CV: the empirical ballpark for biological between-subject variability, the
# value a parameter gets when nothing more specific is known.
OMEGA_GLOBAL_DEFAULT = 0.35

# Per-class defaults. Tight classes are measurement-dominated (their observed
# across-specimen SD is mostly assay noise, so attributing it to omega overstates
# real diversity). ``high`` is the other direction: a trait a clinician sees vary
# across patients, where the default is not a neutral fallback but an understatement.
# A table with only tight roles under-disperses the population on exactly the axes
# that separate patients, which is the failure a VPop cannot afford.
#
# The gaps between these are load-bearing, not just their values: TAU_U in
# workflows/vpop_fit.py is derived from the narrowest one so that the fitted
# pattern cannot move a parameter out of the role it was assigned. Changing a
# number here changes that derivation.
ROLE_OMEGA = {
    "default": OMEGA_GLOBAL_DEFAULT,
    "packing_limit": 0.15,
    "material_constant": 0.10,
    "high": 0.70,
}

# How much we trust the class prior, as a log-sd. tau=0.5 puts the data/prior
# crossover at n~3, so a 6-donor panel already leads (~71%).
CLASS_PRIOR_TAU = 0.5

DEFAULT_OMEGA_CSV = Path(__file__).resolve().parents[1] / "parameters" / "omega_priors.csv"


def load_omega_overrides(path: Path | str = DEFAULT_OMEGA_CSV):
    """pdac role/explicit-omega overrides (validated against :data:`ROLE_OMEGA`)."""
    return _load_omega_overrides(path, role_omega=ROLE_OMEGA)


def load_population_n(targets_dir: Path | str = DEFAULT_SUBMODEL_TARGETS_DIR):
    """Biological n per parameter from pdac's submodel targets."""
    return _load_population_n(targets_dir)


def build_omega_center(
    param_names: list[str],
    *,
    overrides_path: Path | str = DEFAULT_OMEGA_CSV,
    population_sigma: dict[str, float] | None = None,
    population_n: dict[str, int] | None = None,
    tau: float = CLASS_PRIOR_TAU,
) -> tuple[np.ndarray, list[OmegaEntry]]:
    """Build pdac's per-parameter omega center via the generic layered builder,
    injecting pdac's role map / global default / overrides CSV."""
    return _build_omega_center(
        param_names,
        role_omega=ROLE_OMEGA,
        global_default=OMEGA_GLOBAL_DEFAULT,
        overrides_path=overrides_path,
        population_sigma=population_sigma,
        population_n=population_n,
        tau=tau,
    )
