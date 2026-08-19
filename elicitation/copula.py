"""The composite log-space prior, from ``submodel_priors.yaml`` and the CSV.

Reads the marginal fits and the copula correlation the audit pipeline produced,
overlays the parameters that appear only in the priors CSV, and composes the
derived (power-law) children. Moved here from qsp-inference when that repo was
deprecated: this is pdac's copula prior and it belongs with pdac's files.

Usage::

    from elicitation.copula import load_composite_prior_log

    prior, names = load_composite_prior_log(
        "notes/calibration/submodel_priors.yaml", "parameters/pdac_priors.csv",
        derived_yaml="parameters/derived_priors.yaml")
    mu_0, sd_1 = prior.medians_and_log_sd()

**Half of what came across was left behind, and it is worth saying which half.**
The original built a torch ``Distribution``, because an SBI run drew training
theta from it and reweighted by its density: it carried ``sample``, ``log_prob``,
an exact-scorer cache, tempering to a proposal, and the vary-policy overlay. A
population fit calls none of that. It takes each marginal's median and log sd and
the copula's ``R``, and stops. Dropping the rest removed 581 lines and took torch
off the prior path with it.

Composition order is fixed and load-bearing: composite centre, then the CSV
overlay, then derived. A derived child must see composed parents.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy import stats

_LOG_TWO_PI = float(np.log(2.0 * np.pi))

# Clamp on latent uniforms, both directions of the Phi round trip. Truncates at
# ~5.61 sigma, which is past where any marginal here carries mass.
_U_FLOOR = 1e-8

#: Grid sidecars, by path. One file backs every grid marginal in a priors file,
#: so it is read once rather than per parameter.
_GRID_CACHE: dict = {}


@dataclass(frozen=True)
class Composite:
    """A composite log-space prior, reduced to what eq:pop reads off it.

    The object this replaces was a torch ``Distribution`` carrying ``sample``,
    ``log_prob`` and an exact-scorer cache, because an SBI run drew training
    theta from it and reweighted by its density. A population fit does neither:
    it takes each marginal's MEDIAN and log SD, and the copula's ``R``, and that
    reduction is where a fitted marginal's shape stops (eq:muprior is Gaussian).

    So this is three arrays and no behaviour, and dropping the rest took torch
    off the prior path with it.
    """

    param_names: list[str]
    #: One per parameter, in ``param_names`` order. Each answers ``ppf`` and
    #: ``std``; nothing else is read.
    marginals: list
    #: The copula correlation. EPISTEMIC -- the same data constrained these
    #: jointly -- so it belongs on ``mu``. eq:crn's between-patient correlation
    #: is a different object and comes from :mod:`elicitation.loadings`.
    R: np.ndarray

    def medians_and_log_sd(self) -> tuple[np.ndarray, np.ndarray]:
        """``(mu_0, sd_1)``, the only thing a population fit takes from here."""
        return (np.array([m.ppf(0.5) for m in self.marginals], dtype=float),
                np.array([m.std() for m in self.marginals], dtype=float))


def _build_scipy_marginal(marginal: dict):
    """Build a scipy frozen distribution from a marginal spec dict.

    Supports lognormal/normal/gamma/invgamma (used by submodel-prior YAML
    fits) plus uniform/beta (used by CSV priors). Beta parameterization
    follows qsp-inference's convention: ``alpha``/``beta`` keys map to
    scipy's ``a``/``b`` (concentration1, concentration0).
    """
    dist_name = marginal["distribution"]
    if dist_name == "lognormal":
        return stats.lognorm(s=marginal["sigma"], scale=np.exp(marginal["mu"]))
    elif dist_name == "gamma":
        return stats.gamma(marginal["shape"], scale=marginal["scale"])
    elif dist_name == "invgamma":
        return stats.invgamma(marginal["shape"], scale=marginal["scale"])
    elif dist_name == "normal":
        return stats.norm(loc=marginal["mu"], scale=marginal["sigma"])
    elif dist_name == "uniform":
        return stats.uniform(loc=marginal["low"], scale=marginal["high"] - marginal["low"])
    elif dist_name == "beta":
        return stats.beta(marginal["alpha"], marginal["beta"])
    else:
        raise ValueError(f"Unknown marginal distribution: {dist_name}")


class StalePriorFormat(RuntimeError):
    """A priors file predates the marginal format the loader needs."""


class _EmpiricalLogDist:
    """Name shim so guards can identify this the way they identify scipy frozens."""

    name = "empirical_log"


class EmpiricalLogMarginal:
    """A log-space marginal held as a quantile grid against normal scores.

    ``q = Q(z)`` is a monotone cubic through the grid, so ``x = Q(z)`` with
    ``z ~ N(0,1)``. That makes ``ppf``, ``cdf`` and ``logpdf`` exact inverses of
    one another and the density continuous, which a piecewise-linear grid would
    not give: its density is a step function and its gradient is undefined at
    every knot.

    Outside the grid ``Q`` continues linearly in ``z``, which is a Gaussian tail.
    """

    dist = _EmpiricalLogDist()

    def __init__(self, z, q):
        from scipy.interpolate import PchipInterpolator

        self._z = np.asarray(z, dtype=float)
        self._q = np.asarray(q, dtype=float)
        if self._z.shape != self._q.shape or self._z.ndim != 1:
            raise ValueError("z and q must be 1-D and the same length")
        if not np.all(np.diff(self._q) > 0):
            raise ValueError("q must be strictly increasing")

        self._Q = PchipInterpolator(self._z, self._q, extrapolate=True)
        self._dQ = self._Q.derivative()
        # Linear past the ends, so the tails stay Gaussian rather than following
        # a cubic that can turn over and stop being monotone.
        #
        # The slope is regressed over the outer band, not read off the endpoint
        # derivative. The endpoint is the noisiest knot in the grid and the whole
        # tail rides on it: on a known lognormal it came out 0.54 against a true
        # 0.80, which is 3.4 nats of error in the upper tail density.
        k = max(5, len(self._z) // 10)
        self._slope_lo = float(np.polyfit(self._z[:k], self._q[:k], 1)[0])
        self._slope_hi = float(np.polyfit(self._z[-k:], self._q[-k:], 1)[0])

    def _q_of_z(self, z):
        z = np.asarray(z, dtype=float)
        out = self._Q(np.clip(z, self._z[0], self._z[-1]))
        lo, hi = z < self._z[0], z > self._z[-1]
        out = np.where(lo, self._q[0] + self._slope_lo * (z - self._z[0]), out)
        out = np.where(hi, self._q[-1] + self._slope_hi * (z - self._z[-1]), out)
        return out

    def _z_of_q(self, x):
        """Invert ``Q``. Monotone, so a dense probe plus interpolation suffices."""
        x = np.asarray(x, dtype=float)
        probe_z = np.linspace(self._z[0], self._z[-1], 4096)
        probe_q = self._Q(probe_z)
        z = np.interp(x, probe_q, probe_z)
        lo, hi = x < probe_q[0], x > probe_q[-1]
        z = np.where(lo, self._z[0] + (x - probe_q[0]) / self._slope_lo, z)
        z = np.where(hi, self._z[-1] + (x - probe_q[-1]) / self._slope_hi, z)
        return z

    def normal_score(self, x):
        """``Phi^{-1}(F(x))``, without the round trip. Exact at any distance."""
        return self._z_of_q(x)

    def from_normal_score(self, z):
        """Inverse of :meth:`normal_score`."""
        return self._q_of_z(z)

    def ppf(self, u):
        u = np.clip(np.asarray(u, dtype=float), 1e-12, 1.0 - 1e-12)
        return self._q_of_z(stats.norm.ppf(u))

    def cdf(self, x):
        return stats.norm.cdf(self._z_of_q(x))

    def logpdf(self, x):
        """``f(x) = phi(z) / Q'(z)`` at ``z = Q^{-1}(x)``, by change of variables."""
        z = self._z_of_q(x)
        dq = self._dQ(np.clip(z, self._z[0], self._z[-1]))
        dq = np.where(z < self._z[0], self._slope_lo, dq)
        dq = np.where(z > self._z[-1], self._slope_hi, dq)
        return stats.norm.logpdf(z) - np.log(np.maximum(dq, 1e-300))

    def mean(self):
        z = np.linspace(-8.0, 8.0, 4096)
        w = stats.norm.pdf(z)
        return float(np.trapezoid(self._q_of_z(z) * w, z) / np.trapezoid(w, z))

    def std(self):
        z = np.linspace(-8.0, 8.0, 4096)
        w = stats.norm.pdf(z)
        x = self._q_of_z(z)
        m = np.trapezoid(x * w, z) / np.trapezoid(w, z)
        var = np.trapezoid((x - m) ** 2 * w, z) / np.trapezoid(w, z)
        return float(np.sqrt(max(var, 0.0)))


def _csv_log_marginal(csv_row: dict):
    """Build a log-space normal marginal from a priors CSV row.

    Lognormal(mu, sigma) → Normal(mu, sigma) in log-space, exact.
    Other distributions → empirical fit: sample, log-transform, fit Normal.
    """
    dist = csv_row["distribution"]
    p1 = csv_row["p1"]
    p2 = csv_row["p2"]
    if dist in ("lognormal", "asserted"):
        # `asserted`: a standard normal placeholder, overwritten downstream. It
        # has to be a valid marginal because it is one of P in a composite that
        # is built before anything knows which rows the config will assert.
        return stats.norm(loc=p1, scale=p2)
    if dist == "normal":
        marginal_spec = {"distribution": "normal", "mu": p1, "sigma": p2}
    elif dist == "uniform":
        marginal_spec = {"distribution": "uniform", "low": p1, "high": p2}
    elif dist == "beta":
        marginal_spec = {"distribution": "beta", "alpha": p1, "beta": p2}
    else:
        raise ValueError(
            f"_csv_log_marginal: unsupported CSV distribution '{dist}' "
            f"for parameter '{csv_row.get('name', '?')}'. Use 'asserted' for a "
            "parameter whose marginal the caller states rather than elicits."
        )
    orig = _build_scipy_marginal(marginal_spec)
    samples = orig.rvs(size=200_000, random_state=42)
    samples = samples[np.isfinite(samples) & (samples > 0)]
    if samples.size < 100:
        raise ValueError(
            f"_csv_log_marginal: CSV distribution '{dist}' for "
            f"'{csv_row.get('name', '?')}' yielded only {samples.size} "
            "positive samples out of 200k; cannot fit log-space normal."
        )
    log_samples = np.log(samples)
    mu, sigma = float(np.mean(log_samples)), float(np.std(log_samples))
    return stats.norm(loc=mu, scale=sigma)


def _sidecar_digest(path: Path) -> str:
    import hashlib

    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _check_sidecar(yaml_dir: Path, metadata: Mapping) -> None:
    """Fail if the grids on disk are not the ones the priors file was written against.

    The YAML and its sidecar are one artifact in two files, and nothing stops
    them being copied, regenerated or restored separately. A mismatch would
    otherwise surface as marginals silently belonging to a different run.
    """
    entry = (metadata or {}).get("grid_sidecar")
    if not entry:
        return
    path = Path(yaml_dir) / entry["file"]
    if not path.exists():
        raise StalePriorFormat(
            f"priors reference grid sidecar '{entry['file']}' but it is not at "
            f"{path}. The YAML alone does not carry the marginals."
        )
    got = _sidecar_digest(path)
    if got != entry["sha256"]:
        raise StalePriorFormat(
            f"grid sidecar '{entry['file']}' does not match the priors file that "
            f"references it (sha256 {got[:12]} vs {entry['sha256'][:12]}). "
            "Regenerate both together."
        )


def _load_grid_sidecar(npz_path: Path):
    """``(z, q)`` from a grids ``.npz``. Cached: one file serves every marginal."""
    npz_path = Path(npz_path)
    cached = _GRID_CACHE.get(npz_path)
    if cached is not None:
        return cached
    if not npz_path.exists():
        raise StalePriorFormat(
            f"the priors file references grid sidecar '{npz_path.name}' but it is "
            f"not next to it at {npz_path}. The YAML alone does not carry the "
            "marginals; both files move together."
        )
    with np.load(npz_path, allow_pickle=True) as f:
        out = (np.asarray(f["z"], dtype=float), np.asarray(f["q"], dtype=float))
    _GRID_CACHE[npz_path] = out
    return out


def _log_transform_marginal(marginal_spec: dict, yaml_dir: Path | None = None):
    """Build the log-space marginal a ``submodel_priors.yaml`` entry describes.

    ``empirical_log`` is the posterior's own shape, held as a quantile grid.
    ``lognormal`` maps to ``Normal(mu, sigma)`` exactly and stays supported for
    entries written before the grid.

    Nothing else is accepted. Gamma and inverse-gamma entries used to be sampled
    and refitted to a normal here, which discarded the shape the family had been
    selected for and made every marginal in the composite prior Gaussian: the
    prior was a multivariate lognormal whatever stage 1 found. A copula exists to
    keep the marginals and the dependence separate, so the marginals are no
    longer collapsed.
    """
    dist_name = marginal_spec["distribution"]
    if dist_name == "empirical_log":
        if "grid" in marginal_spec:
            if yaml_dir is None:
                raise StalePriorFormat(
                    "this marginal lives in a grid sidecar, so the loader needs "
                    "the priors file's directory to find it."
                )
            z, q = _load_grid_sidecar(Path(yaml_dir) / marginal_spec["grid"])
            return EmpiricalLogMarginal(z, q[int(marginal_spec["index"])])
        return EmpiricalLogMarginal(marginal_spec["z"], marginal_spec["q"])
    if dist_name == "lognormal":
        return stats.norm(loc=marginal_spec["mu"], scale=marginal_spec["sigma"])
    # Deliberately not a ValueError: the caller's degenerate-marginal fallback
    # catches those and substitutes the CSV prior. A stale file is not a
    # degenerate parameter, and silently answering it with rubric defaults is
    # the failure this whole path exists to avoid.
    raise StalePriorFormat(
        f"_log_transform_marginal: marginal '{dist_name}' is not a log-space "
        "shape. Regenerate submodel_priors.yaml so the entry carries an "
        "'empirical_log' grid."
    )


def load_composite_prior_log(
    yaml_path: str | Path,
    csv_path: str | Path,
    derived_yaml: str | Path | None = None,
) -> tuple[Composite, list[str]]:
    """Load a composite log-space prior: copula for submodel params, independent for the rest.

    Parameters in submodel_priors.yaml get their fitted marginals and copula
    correlations. Parameters only in the CSV get independent normal priors
    (from lognormal mu/sigma). The returned prior covers all CSV parameters
    in CSV order.

    Args:
        yaml_path: Path to submodel_priors.yaml from the audit pipeline.
        csv_path: Path to the full priors CSV (e.g. pdac_priors.csv).
        derived_yaml: Optional derived-parameter policy (see
            :func:`apply_derived_priors`). When given, the listed params are
            replaced by power-law children of their parents.

    Returns:
        (prior, param_names) where prior operates in log-space and covers
        all parameters from the CSV.
    """
    import csv as csv_mod
    from ruamel.yaml import YAML

    # Load YAML params
    yaml = YAML()
    with open(yaml_path) as f:
        yaml_data = yaml.load(f)

    _check_sidecar(Path(yaml_path).parent, yaml_data.get("metadata") or {})
    yaml_entries = {p["name"]: p for p in yaml_data["parameters"]}

    # Load CSV params (preserves ordering). Capture the distribution field
    # so non-lognormal CSV priors (normal, uniform, beta) can be honored
    # for the params not in submodel_priors.yaml. dist_param1/2 are kept
    # under their original names; the marginal spec dict downstream maps
    # them to the right scipy/stats arguments per distribution.
    csv_params = []
    with open(csv_path, "r", encoding="utf-8") as f:
        reader = csv_mod.DictReader(f)
        for row in reader:
            dist = row.get("distribution", "lognormal").strip()
            # `asserted` is a row that carries NO elicited numbers: the
            # parameter exists, in this position, and its marginal is stated by
            # the campaign config instead. The placeholder below is overwritten
            # by Prior.assert_marginal before anything reads it -- and the
            # campaign refuses a row marked this way that nothing asserts, so
            # the placeholder cannot reach a fit.
            blank = dist == "asserted"
            csv_params.append(
                {
                    "name": row["name"],
                    "distribution": dist,
                    "p1": 0.0 if blank else float(row["dist_param1"]),
                    "p2": 1.0 if blank else float(row["dist_param2"]),
                }
            )

    param_names = [p["name"] for p in csv_params]
    n = len(param_names)

    # Build marginals: YAML entries override CSV. Fall back to the CSV's
    # declared distribution if the YAML marginal is degenerate (e.g.
    # parameterizer fit a gamma with scale=0 from a posterior pinned at
    # zero). The CSV path is log-space — for non-lognormal distributions
    # we sample from the named distribution and fit a normal to log-samples,
    # matching the empirical-fit pattern used for gamma/invgamma marginals
    # from YAML.
    marginals = []
    fallback_params: list[str] = []
    for p in csv_params:
        if p["name"] in yaml_entries:
            try:
                marginals.append(_log_transform_marginal(
                    yaml_entries[p["name"]]["marginal"], Path(yaml_path).parent))
                continue
            except (ValueError, ZeroDivisionError, FloatingPointError):
                fallback_params.append(p["name"])
        marginals.append(_csv_log_marginal(p))
    if fallback_params:
        import warnings

        warnings.warn(
            f"load_composite_prior_log: {len(fallback_params)} YAML marginal(s) "
            f"failed log-domain fit; falling back to CSV lognormal: {fallback_params}",
            stacklevel=2,
        )

    # Build correlation matrix: identity everywhere, copula block for YAML params
    R = np.eye(n)
    copula = yaml_data.get("copula")
    if copula and copula.get("correlation"):
        copula_params = copula["parameters"]
        R_sub = np.array(copula["correlation"])
        for i, pi in enumerate(copula_params):
            for j, pj in enumerate(copula_params):
                if pi in param_names and pj in param_names:
                    fi = param_names.index(pi)
                    fj = param_names.index(pj)
                    R[fi, fj] = R_sub[i, j]

    prior = Composite(param_names=param_names, marginals=marginals, R=R)

    if derived_yaml is not None:
        prior = apply_derived_priors(prior, load_derived_specs(derived_yaml))

    return prior, param_names


def _log_marginal_loc_scale(marginal) -> tuple[float, float]:
    """Recover (mu, sigma) from a log-space marginal.

    The log-space loaders (``_log_transform_marginal`` / ``_csv_log_marginal``)
    always return a ``scipy.stats.norm`` frozen distribution, so ``mean``/``std``
    are exactly the normal's ``loc``/``scale``. Guarded so a non-log prior
    (lognormal marginals) can't silently be misread as if it were log-space.
    """
    name = getattr(getattr(marginal, "dist", None), "name", None)
    # A grid is log-space by construction, and its mean/std are the log-domain
    # moments the overlay wants. It is not a normal, so the overlay reduces it to
    # a location and a scale and the posterior's shape is dropped for that use.
    if name not in ("norm", "empirical_log"):
        raise ValueError(
            "sigma-overlay requires a log-space prior (normal or empirical_log "
            f"marginals); got marginal '{name or '?'}'. Pass the output of "
            "load_composite_prior_log / load_copula_prior_log."
        )
    return float(marginal.mean()), float(marginal.std())


def load_derived_specs(path: str | Path) -> dict[str, dict]:
    """Parse a derived-parameter policy YAML into a spec dict.

    Schema (see the class docstring on :func:`apply_derived_priors`)::

        parameters:
          <derived_name>:
            parents: {<parent_name>: <power>, ...}   # power on each parent
            log_coeff: <float>                        # ln of the multiplicative constant
            sigma_coeff: <float>                      # log-space scatter of the constant
            provenance: <str>                         # optional, human note

    Returns ``{name: {parents, log_coeff, sigma_coeff, provenance}}``.
    """
    from ruamel.yaml import YAML

    yaml = YAML()
    with open(path) as f:
        data = yaml.load(f)
    out: dict[str, dict] = {}
    for name, spec in (data.get("parameters") or {}).items():
        parents = {str(k): float(v) for k, v in (spec.get("parents") or {}).items()}
        if not parents:
            raise ValueError(f"derived param '{name}' has no parents.")
        out[str(name)] = {
            "parents": parents,
            "log_coeff": float(spec.get("log_coeff", 0.0)),
            "sigma_coeff": float(spec.get("sigma_coeff", 0.0)),
            "provenance": spec.get("provenance", ""),
        }
    return out


def _derived_topo_order(specs: dict[str, dict]) -> list[str]:
    """Order derived params so each is processed after its derived parents.

    A derived param may reference another derived param; that parent's marginal
    must be finalized first. Non-derived (base) parents impose no ordering.
    Raises on a cycle.
    """
    derived_names = set(specs)
    ordered: list[str] = []
    seen: set[str] = set()
    temp: set[str] = set()

    def visit(nm: str):
        if nm in seen:
            return
        if nm in temp:
            raise ValueError(f"cycle in derived-parameter dependencies at '{nm}'.")
        temp.add(nm)
        for parent in specs[nm]["parents"]:
            if parent in derived_names:
                visit(parent)
        temp.discard(nm)
        seen.add(nm)
        ordered.append(nm)

    for nm in specs:
        visit(nm)
    return ordered


def apply_derived_priors(
    prior: Composite,
    derived_specs: dict[str, dict],
) -> Composite:
    """Inject derived parameters into a log-space composite prior.

    A derived parameter is a multiplicative (power-law) child of its parents::

        value_d = coeff * prod_i parent_i ** power_i,   coeff ~ LogNormal(log_coeff, sigma_coeff)

    In log-space this is a linear-Gaussian child:
    ``log v_d = log_coeff + sum_i power_i * log parent_i + eps``, ``eps ~ N(0, sigma_coeff^2)``.
    Because the composite prior is a Gaussian copula over log-normal marginals,
    the child is exactly representable as one more copula dimension — so this
    returns a plain ``Composite``. The child's marginal and its correlation to every base
    param are derived closed-form from the parents' marginals and the base
    correlation ``R`` (with ``Sigma_ij = sigma_i sigma_j R_ij``)::

        mu_d    = log_coeff + sum_i power_i * mu_i
        sigma_d = sqrt(a^T Sigma a + sigma_coeff^2)          # a = power vector
        R_dk    = (sum_i power_i sigma_i R_ik) / sigma_d

    The derived param must already be a column of ``prior`` (from the CSV); its
    CSV marginal is OVERWRITTEN here — the CSV row is only a fallback for when no
    derived spec is supplied. Exact when parent marginals are normal-in-log
    (lognormal CSV rows); a moment-matched approximation for fitted non-normal
    marginals, consistent with how the copula already treats them.

    Args:
        prior: A log-space ``Composite`` (from ``load_composite_prior_log``
            / ``load_overlay_prior_log``).
        derived_specs: Output of :func:`load_derived_specs`.

    Returns:
        A new ``Composite`` with the derived columns replaced.
    """
    if not derived_specs:
        return prior

    names = list(prior.param_names)
    idx = {nm: i for i, nm in enumerate(names)}
    marginals = list(prior.marginals)
    R = np.array(prior.R, dtype=np.float64).copy()
    n = len(names)

    missing = [nm for nm in derived_specs if nm not in idx]
    if missing:
        raise ValueError(
            f"derived params not present as prior columns (add them to the CSV "
            f"first): {missing}"
        )

    for nm in _derived_topo_order(derived_specs):
        spec = derived_specs[nm]
        d = idx[nm]
        bad_parents = [p for p in spec["parents"] if p not in idx]
        if bad_parents:
            raise ValueError(f"derived '{nm}' references unknown parent(s): {bad_parents}")

        # Current (μ, σ) of every column — parents already-processed derived
        # columns carry their finalized values via topo order.
        mu = np.array([_log_marginal_loc_scale(m)[0] for m in marginals])
        sig = np.array([_log_marginal_loc_scale(m)[1] for m in marginals])
        Sigma = np.outer(sig, sig) * R

        a = np.zeros(n)
        for p, power in spec["parents"].items():
            a[idx[p]] = power

        mu_d = spec["log_coeff"] + float(a @ mu)
        var_d = float(a @ Sigma @ a) + spec["sigma_coeff"] ** 2
        sigma_d = float(np.sqrt(max(var_d, 1e-12)))

        # Correlation of the child to every base column k: (Σa)_k / (σ_d σ_k).
        Sig_a = Sigma @ a
        with np.errstate(divide="ignore", invalid="ignore"):
            R_d = Sig_a / (sigma_d * sig)
        R_d = np.nan_to_num(R_d, nan=0.0, posinf=0.0, neginf=0.0)
        R_d = np.clip(R_d, -0.999, 0.999)

        marginals[d] = stats.norm(loc=mu_d, scale=sigma_d)
        R[d, :] = R_d
        R[:, d] = R_d
        R[d, d] = 1.0

    return Composite(param_names=names, marginals=marginals, R=R)


