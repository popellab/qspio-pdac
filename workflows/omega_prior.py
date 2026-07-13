"""Layered population-spread (omega) prior source.

omega is BETWEEN-PATIENT variability. Before this module, the hierarchical runner
centred omega on the *composite prior's* log-marginal std -- i.e. on the flat-SBI
prior width, which is epistemic uncertainty about a population CENTER. That is the
SEM-vs-SD conflation one level up: `rho_CD8_max` carries sigma=1.5 because the SBI
fit is scale-degenerate in it, not because patients differ by ~180% CV. Reused as
omega it over-disperses the virtual population.

So omega gets its own source, layered (strongest last):

  1. global default   -- OMEGA_GLOBAL_DEFAULT, applied to anything more specific
  2. per-class        -- `role` in parameters/omega_priors.csv (packing limits and
                         material constants are tight; they are measurement-dominated,
                         not diverse)
  3. explicit         -- an `omega` value in that CSV, for params we have a belief about
  4. data-derived     -- the submodel `population` block, SHRUNK toward levels 1-3 by
                         its own sample size (MBMA), not hard-substituted

Level 4 is a shrinkage combine on purpose. A sample SD from n=6 donors is itself
~30% uncertain, so it should PULL omega, not PIN it. sd(log s) ~ 1/sqrt(2(n-1)),
so precision 2(n-1) weighs the data against a class-prior precision of 1/tau^2:
omega = prior when n is tiny, -> data as n grows.

See notes/calibration/unit_panel_spread_design.md 6.1.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

import numpy as np

# ~36% CV. The empirical ballpark for biological between-subject variability, and
# the value any parameter gets when we know nothing more specific about it.
OMEGA_GLOBAL_DEFAULT = 0.35

# Per-class defaults. Tight classes are the Q2 "measurement-dominated" cases: their
# observed across-specimen SD is mostly assay noise, so attributing it to omega
# overstates real diversity.
ROLE_OMEGA = {
    "default": OMEGA_GLOBAL_DEFAULT,
    "packing_limit": 0.15,
    "material_constant": 0.10,
}

# How much we trust the class prior, as a log-sd. Sets the weight the level-4
# shrinkage gives the data: precision 1/tau^2 against the data's 2(n-1).
# tau=0.5 puts the crossover at n~3, so a 6-donor panel already leads (~71%).
CLASS_PRIOR_TAU = 0.5

DEFAULT_OMEGA_CSV = Path(__file__).resolve().parents[1] / "parameters" / "omega_priors.csv"


@dataclass(frozen=True)
class OmegaEntry:
    """One parameter's omega, and where it came from."""

    name: str
    omega: float
    level: str  # global_default | role | explicit | data_shrunk
    role: str = "default"
    prior_omega: float | None = None  # levels 1-3 value, before any data shrinkage
    data_omega: float | None = None  # raw population-block sigma, pre-shrinkage
    n_biological: int | None = None


def load_omega_overrides(path: Path | str = DEFAULT_OMEGA_CSV) -> dict[str, tuple[str, float | None]]:
    """Read the role / explicit-omega overrides. Missing file = no overrides."""
    path = Path(path)
    if not path.exists():
        return {}
    out: dict[str, tuple[str, float | None]] = {}
    with path.open() as fh:
        rows = csv.DictReader(line for line in fh if not line.lstrip().startswith("#"))
        for row in rows:
            name = (row.get("name") or "").strip()
            if not name:
                continue
            role = (row.get("role") or "default").strip() or "default"
            if role not in ROLE_OMEGA:
                raise ValueError(
                    f"omega_priors.csv: parameter '{name}' has unknown role '{role}'. "
                    f"Known roles: {sorted(ROLE_OMEGA)}"
                )
            raw = (row.get("omega") or "").strip()
            explicit = float(raw) if raw else None
            if explicit is not None and not (0.0 < explicit < 5.0):
                raise ValueError(
                    f"omega_priors.csv: parameter '{name}' has implausible omega={explicit}. "
                    "omega is a log-sd; expected roughly (0, 2)."
                )
            out[name] = (role, explicit)
    return out


def load_population_n(
    targets_dir: Path | str = "calibration_targets/submodel_targets",
) -> dict[str, int]:
    """Biological n behind each parameter's population-spread data.

    Walks the submodel targets and, for every parameter a target constrains, takes
    the largest ``n_biological`` among that target's population-feeding
    ``observed_distribution`` entries. That n is what weighs the data against the
    class prior in the level-4 shrinkage; a parameter with no migrated target simply
    does not appear, and its prior stands.
    """
    import yaml

    pop_sources = {"across_patient", "biological_experimental"}
    out: dict[str, int] = {}
    for path in sorted(Path(targets_dir).glob("*.yaml")):
        if "submodel_config" in path.name:
            continue
        try:
            doc = yaml.safe_load(path.read_text()) or {}
        except yaml.YAMLError:
            continue
        cal = doc.get("calibration") or {}
        entries = cal.get("error_model") or []
        if isinstance(entries, dict):
            entries = [entries]
        ns = [
            int(od["n_biological"])
            for e in entries
            if isinstance(e, dict)
            for od in [e.get("observed_distribution") or {}]
            if od.get("spread_source") in pop_sources and od.get("n_biological")
        ]
        if not ns:
            continue
        n_max = max(ns)
        for spec in cal.get("parameters") or []:
            name = spec.get("name") if isinstance(spec, dict) else spec
            if not name or (isinstance(spec, dict) and spec.get("nuisance")):
                continue
            out[name] = max(out.get(name, 0), n_max)
    return out


def _shrink_toward_prior(
    data_omega: float, n: int, prior_omega: float, *, tau: float = CLASS_PRIOR_TAU
) -> float:
    """MBMA shrinkage of a sample spread toward the class prior, weighted by n.

    Works in log space: log(s) has sampling sd ~ 1/sqrt(2(n-1)), so it carries
    precision 2(n-1) against the prior's 1/tau^2. n<=1 carries no information and
    returns the prior untouched.
    """
    if n is None or n <= 1 or not np.isfinite(data_omega) or data_omega <= 0:
        return prior_omega
    prec_data = 2.0 * (n - 1)
    prec_prior = 1.0 / (tau**2)
    log_omega = (prec_data * np.log(data_omega) + prec_prior * np.log(prior_omega)) / (
        prec_data + prec_prior
    )
    return float(np.exp(log_omega))


def build_omega_center(
    param_names: list[str],
    *,
    overrides_path: Path | str = DEFAULT_OMEGA_CSV,
    population_sigma: dict[str, float] | None = None,
    population_n: dict[str, int] | None = None,
    tau: float = CLASS_PRIOR_TAU,
) -> tuple[np.ndarray, list[OmegaEntry]]:
    """Build the per-parameter omega center by walking the four layers.

    Args:
        param_names: parameters in the order the hyperprior expects them.
        overrides_path: parameters/omega_priors.csv (role + explicit omega).
        population_sigma: name -> population-scale log-sd from the submodel
            `population` block. Shrunk toward the level-1/2/3 value, not substituted.
        population_n: name -> biological n behind that sigma. Absent or <=1 means the
            data cannot outweigh the prior and the prior stands.
        tau: how much we trust the class prior (log-sd).

    Returns:
        (omega array aligned to param_names, per-parameter provenance).
    """
    overrides = load_omega_overrides(overrides_path)
    population_sigma = population_sigma or {}
    population_n = population_n or {}

    omega = np.empty(len(param_names), dtype=np.float64)
    provenance: list[OmegaEntry] = []

    for j, name in enumerate(param_names):
        role, explicit = overrides.get(name, ("default", None))

        # Levels 1-3: the prior omega, before any data.
        if explicit is not None:
            prior_omega, level = explicit, "explicit"
        elif role != "default":
            prior_omega, level = ROLE_OMEGA[role], "role"
        else:
            prior_omega, level = OMEGA_GLOBAL_DEFAULT, "global_default"

        # Level 4: shrink the data toward it, weighted by n.
        data_omega = population_sigma.get(name)
        n_bio = population_n.get(name)
        if data_omega is not None:
            value = _shrink_toward_prior(data_omega, n_bio, prior_omega, tau=tau)
            level = "data_shrunk"
        else:
            value = prior_omega

        omega[j] = value
        provenance.append(
            OmegaEntry(
                name=name,
                omega=float(value),
                level=level,
                role=role,
                prior_omega=float(prior_omega),
                data_omega=None if data_omega is None else float(data_omega),
                n_biological=n_bio,
            )
        )

    return omega, provenance


def write_provenance(provenance: list[OmegaEntry], path: Path | str) -> None:
    """Dump the per-parameter omega provenance for audit."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["name", "omega", "level", "role", "prior_omega", "data_omega", "n_biological"])
        for e in provenance:
            w.writerow(
                [
                    e.name,
                    f"{e.omega:.6g}",
                    e.level,
                    e.role,
                    "" if e.prior_omega is None else f"{e.prior_omega:.6g}",
                    "" if e.data_omega is None else f"{e.data_omega:.6g}",
                    "" if e.n_biological is None else e.n_biological,
                ]
            )
