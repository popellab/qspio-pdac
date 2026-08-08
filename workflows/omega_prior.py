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

import json
from pathlib import Path

import numpy as np

from qsp_inference.targets import OmegaEntry, write_provenance
from qsp_inference.targets.correlation import correlation_from_loadings
from qsp_inference.targets.omega import (
    build_omega_center as _build_omega_center,
    load_omega_overrides as _load_omega_overrides,
    load_population_n as _load_population_n,
)

DEFAULT_SUBMODEL_TARGETS_DIR = "calibration_targets/submodel_targets"
DEFAULT_AXES_YAML = Path(__file__).resolve().parents[1] / "parameters" / "omega_axes.yaml"
DEFAULT_LOADINGS = (Path(__file__).resolve().parents[1] / "parameters" / "elicitation"
                    / "drivers" / "loadings.json")

__all__ = [
    "OMEGA_GLOBAL_DEFAULT",
    "ROLE_OMEGA",
    "CLASS_PRIOR_TAU",
    "DEFAULT_OMEGA_CSV",
    "OmegaEntry",
    "load_omega_overrides",
    "load_population_n",
    "build_omega_center",
    "build_omega_corr",
    "write_provenance",
]

# ~36% CV: the empirical ballpark for biological between-subject variability, the
# value a parameter gets when nothing more specific is known.
OMEGA_GLOBAL_DEFAULT = 0.35

# Per-class defaults. Every name states the WARRANT for the width rather than the
# width itself, because the same number gets claimed for incompatible reasons and
# a reader has to be able to tell which claim is being made from the role alone.
# That is why there is no ``high``: it named the width, and it was carrying two
# different arguments at once (a clinician observes this vary / the model is
# coarse here), which is the confusion the split removes.
#
#   patient_trait      clinically observed to vary a lot from patient to patient
#   lumped             stands in for structure the model does not resolve, so its
#                      spread is the coarseness varying and not an observation
#   default            a biological quantity with no reason to be special (~36% CV)
#   packing_limit      a geometric ceiling (cell diameter, volume-fraction cap)
#   material_constant  a property of matter, the same in every person
#   structural         not a physical quantity at all: a numerical gate that exists
#                      to make an equation behave. Tightest on purpose, because
#                      varying it across patients has no meaning, whereas a
#                      material constant at least has real measurement spread.
#                      Kept apart from material_constant so this file does not
#                      assert chemistry a reviewer could check and falsify.
#
# 0.50 is not picked: sqrt(0.35 * 0.70) = 0.495 is the log-midpoint of its two
# neighbours, so it privileges neither.
#
# A role says how wide. It never says on what scale -- that is the `scale` column
# in omega_priors.csv, and the two are orthogonal (phi_col_max is a packing_limit
# on a logit margin).
#
# The gaps between these are load-bearing, not just their values: TAU_U in
# workflows/vpop_fit.py is derived from the narrowest one so that the fitted
# pattern cannot move a parameter out of the role it was assigned. Changing a
# number here changes that derivation.
ROLE_OMEGA = {
    "patient_trait": 0.70,
    "lumped": 0.50,
    "default": OMEGA_GLOBAL_DEFAULT,
    "packing_limit": 0.15,
    "material_constant": 0.10,
    "structural": 0.05,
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


def build_omega_corr(
    param_names: list[str],
    *,
    axes_path: Path | str = DEFAULT_AXES_YAML,
    loadings_path: Path | str = DEFAULT_LOADINGS,
) -> tuple[np.ndarray, list[str]]:
    """eq:crn's ``R``: pdac's axis loadings resolved into a correlation matrix.

    Derived at call time from the two committed inputs rather than read from a
    stored matrix. A 271x271 matrix is not reviewable in a diff and would drift
    from the loadings that justify it; these two files are what a reader can
    actually argue with.

    A parameter with no loading is uncorrelated with everything, which is the
    common case and not a failure: 164 of the 271 carry none.
    """
    import json

    import yaml

    axes = [a["name"] for a in yaml.safe_load(Path(axes_path).read_text())["axes"]]
    records = json.loads(Path(loadings_path).read_text())
    loadings = {r["name"]: r["loadings"] for r in records}
    R, _, unknown = correlation_from_loadings(param_names, loadings, axes)
    if unknown:
        raise ValueError(
            f"axis loadings name axes that {axes_path} does not declare: "
            f"{unknown}. An undeclared axis is a typo, and dropping it silently "
            f"would remove a correlation someone asserted."
        )
    return R, axes


def elicitation_report(names, prov, root: Path) -> list[str]:
    """What the omega roles rest on, per parameter, as lines to print.

    ``omega_priors.csv`` records only deviations, so a parameter absent from it
    is indistinguishable in that file from one nobody considered. The elicitation
    does distinguish them: ``role/votes.json`` carries a verdict, five persona
    votes and a consensus flag for every parameter.

    Three things are worth saying out loud before a fit, because none of them is
    visible in the width the fit ends up using:

    - how many parameters take the global default, and whether the elicitation
      agreed that they should;
    - the parameters where the personas did NOT reach consensus. ``votes.json``
      still records a majority role, but ``elicit_omega`` withholds a split
      verdict from ``candidates.csv`` on purpose, so it never reaches the CSV and
      the parameter runs at the default. Those are unresolved judgement calls
      being settled by fallthrough, and they should be named;
    - any parameter whose elicited role disagrees with the role in force.
    """
    votes_path = root / "parameters/elicitation/role/votes.json"
    lines = [f"omega roles     {len(names)} parameters"]
    by_role: dict[str, int] = {}
    for e in prov:
        by_role[e.role] = by_role.get(e.role, 0) + 1
    lines.append("  " + "  ".join(f"{k} {v}" for k, v in sorted(by_role.items())))

    if not votes_path.exists():
        lines.append(f"  NO ELICITATION at {votes_path}: every role above is a "
                     f"rubric default nobody voted on")
        return lines

    votes = {v["name"]: v for v in json.loads(votes_path.read_text())}
    missing = [n for n in names if n not in votes]
    if missing:
        lines.append(f"  {len(missing)} parameters carry no vote at all: "
                     f"{missing[:6]}{' ...' if len(missing) > 6 else ''}")

    split, disagree = [], []
    for n, e in zip(names, prov):
        v = votes.get(n)
        if v is None:
            continue
        if not v.get("consensus"):
            split.append((n, v.get("role"), e.role, v.get("votes")))
        elif v.get("role") and v["role"] != e.role:
            disagree.append((n, v["role"], e.role))

    lines.append(f"  elicited, consensus reached   "
                 f"{sum(1 for n in names if votes.get(n, {}).get('consensus'))}")
    if split:
        lines.append(f"  NO CONSENSUS, running at the role in force: {len(split)}")
        for n, want, got, tally in split:
            lines.append(f"    {n:<28} majority {want or '-':<18} in force {got:<18} {tally}")
    if disagree:
        lines.append(f"  ELICITED ROLE NOT IN FORCE: {len(disagree)} "
                     f"(consensus reached and omega_priors.csv does not carry it)")
        for n, want, got in disagree:
            lines.append(f"    {n:<28} elicited {want:<18} in force {got}")
    return lines
