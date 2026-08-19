"""Stage 0. The submodel elicitation, reduced to the five arrays eq:pop needs.

What a campaign starts from is not a prior object, it is a pile of project
inputs: fitted submodel marginals, a derived-parameter YAML, a role table for
between-patient widths, and an axis loading file. This stage is the only one that
reads any of them. Everything after it reads the artifact written here.

That containment is deliberate and it is the point of the whole folder.
:class:`vpop.prior.Prior` is five arrays and says so: *how a project arrives at
them is its own business, so nothing here reads a file or fits a marginal*. So
the parsing lives in :mod:`elicitation`, beside the files it parses, and this
stage is composition only -- it calls that, calls vpop, and writes one artifact.

The arithmetic that is NOT project-specific went to vpop rather than being
copied: eq:crn's ``R`` is :func:`vpop.prior.correlation_from_loadings`, and what
stays here is the vocabulary it resolves (which word means which loading, and how
much of a parameter the axes may explain), because that is an elicitation
protocol and not mathematics.

**The reduction is where a fitted marginal's shape stops.** eq:muprior is
Gaussian, so a composite copula marginal enters as its median and its log sd and
nothing else survives. That is a modelling claim, not a convenience, and it is
worth stating in the paper: the stage-1 posterior's skew is discarded here.

**Two correlations, and they are different claims.**

``L_sigma_1`` carries the stage-1 copula's ``R``. That one is EPISTEMIC -- the
same data constrained these parameters jointly -- so it belongs on ``mu``, which
is what eq:muprior is uncertain about.

``L_R`` carries ``R_bp`` from the axis loadings. That one is BETWEEN-PATIENT: a
patient high on the desmoplasia axis is high in every parameter loading on it.
164 of 271 parameters load on nothing and are independent, which is the honest
default. Using the epistemic ``R`` here instead -- which an earlier version of
this pipeline did for 66 parameters while asserting independence for the other
205 -- is worse than either choice made consistently, and it is invisible: every
marginal stays right and only the joint moves.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

from campaign.config import Config
from vpop.ladder import (sha256_array, sha256_config, sha256_file, stage_dir,
                         write_meta)

__all__ = ["build", "load", "run"]


def build(cfg: Config):
    """The five arrays, from the checkout. Returns ``(Prior, provenance)``."""
    import jax

    # Before any jax array exists. apply_margins is jax and jax defaults to
    # float32, which would build the pool at ~7 significant digits while the fit
    # calls the surrogate with float64 theta -- the pool-and-fit mismatch this
    # whole convention exists to prevent.
    jax.config.update("jax_enable_x64", True)

    from vpop.model.predict import logit_median_coords
    from vpop.prior import Prior

    from elicitation.copula import load_composite_prior_log
    from elicitation.loadings import build_correlation
    from elicitation.omega import build_omega_center
    from elicitation.roles import (CLASS_PRIOR_TAU, OMEGA_GLOBAL_DEFAULT,
                                   ROLE_OMEGA)

    inp = cfg.inputs

    # No vary policy, matching the pool this prior will draw. That is not an
    # oversight to tidy up: a vary policy pins by driving sigma to zero, and
    # three of the four parameters omega_priors.csv calls `high` sit outside the
    # one this project carries, so applying it here would give a 0.70
    # between-patient width to directions the pool never moved. Applying it on
    # one side only is worse still: the surrogate and the prior would then
    # disagree about which directions exist at all.
    composite, names = load_composite_prior_log(
        inp.submodel_priors, inp.priors_csv, derived_yaml=inp.derived_priors)
    # The stage-1 copula's correlation, and the one place it belongs: eq:muprior
    # is epistemic, so "the same data constrained these jointly" is exactly the
    # right claim about mu. eq:crn takes its own R from the axis loadings below.
    L_R_prior = np.linalg.cholesky(np.asarray(composite.R, dtype=float))
    P = len(names)

    # eq:crn's omega_0. Every entry is a rubric: the role table resolves against
    # parameters/omega_priors.csv and falls back to a global default, so a
    # parameter's width says what KIND of thing it is and never what any data
    # measured. `prov` is the resolved P-row table, carried because the short CSV
    # records only the deviations and an unaudited default is the failure mode.
    omega_0, prov = build_omega_center(
        list(names), role_omega=ROLE_OMEGA,
        global_default=OMEGA_GLOBAL_DEFAULT, overrides_path=inp.omega_roles,
        tau=CLASS_PRIOR_TAU)

    # Which margin each width is a standard deviation ON. A quantity bounded on
    # (0, 1) cannot take a lognormal margin at any width without putting patients
    # outside its bound, so this is a property of the quantity and not of how
    # wide we think it is -- orthogonal to the role.
    logit = np.array([e.scale == "logit" for e in prov], dtype=bool)

    # The marginals reduced: a median and a log sd, and nothing else survives.
    mu_0, sd_1 = composite.medians_and_log_sd()
    # A logit-margin parameter's mu is the LOGIT of its median, not its log, so
    # both move here. Done once, through the same helper the cloud uses, which is
    # what keeps the pool and the fit in one coordinate.
    mu_0, sd_1 = logit_median_coords(mu_0, sd_1, logit)

    R_bp, axes = build_correlation(list(names), axes_path=inp.omega_axes,
                                   loadings_path=inp.omega_loadings)

    prior = Prior(names=names, mu_0=mu_0,
                  L_sigma_1=sd_1[:, None] * np.asarray(L_R_prior),
                  omega_0=np.asarray(omega_0, dtype=float),
                  L_R=np.linalg.cholesky(np.asarray(R_bp, dtype=float)),
                  logit=logit)

    # The asserted marginals, applied LAST so they overwrite whatever the
    # elicitation happened to produce for those parameters rather than being
    # blended with it. A parameter is in this block precisely because nobody
    # elicited it, and until 2026-08-18 its three numbers were carried in the
    # elicitation files themselves -- where they were indistinguishable from
    # fitted ones, and where the omega row's own comment had to say in prose
    # that it was not.
    # The CSV's own declaration of which rows carry no elicited numbers, checked
    # against the config's, both ways. A row marked `asserted` that nothing
    # asserts would reach the fit on the standard-normal placeholder the loader
    # substitutes -- finite, plausible, and nobody's claim.
    import csv as _csv

    with open(inp.priors_csv, encoding="utf-8") as f:
        marked = {r["name"] for r in _csv.DictReader(f)
                  if (r.get("distribution") or "").strip() == "asserted"}
    if marked != set(cfg.asserted):
        raise SystemExit(
            f"{inp.priors_csv} marks {sorted(marked)} as `asserted` and "
            f"campaign.yaml asserts {sorted(cfg.asserted)}. They are two halves "
            f"of one statement: the CSV says the parameter exists and carries "
            f"no elicited numbers, the config supplies them. A row marked and "
            f"not asserted gets a standard-normal placeholder; a parameter "
            f"asserted and not marked has its elicited numbers silently "
            f"overwritten.")

    where = {n: j for j, n in enumerate(names)}
    for name, m in cfg.asserted.items():
        if name not in where:
            raise SystemExit(
                f"campaign.yaml asserts {name!r}, which is not a parameter of "
                f"this prior. The parameter VECTOR and its ORDER are "
                f"parameters/pdac_priors.csv: asserting a marginal states three "
                f"numbers about a parameter, it does not add one, and appending "
                f"one would shift every index after it in a pool that has "
                f"already been simulated.")
        prior = prior.assert_marginal(name, median=float(m["median"]),
                                      log_sd=float(m["log_sd"]),
                                      omega=float(m["omega"]))
    return prior, {"omega_prov": prov, "bp_axes": axes, "P": P,
                   "n_logit": int(logit.sum()),
                   "n_independent": int((np.abs(np.asarray(R_bp)
                                                - np.eye(P)).sum(1) == 0).sum())}


def run(cfg: Config) -> Path:
    """Build the prior and freeze it. Returns the artifact directory."""
    from vpop.prior import save_prior

    prior, prov = build(cfg)
    out = stage_dir(cfg, "prior")

    save_prior(out / "prior.npz", prior)

    # The resolved role table, written out. The CSV records only deviations from
    # the global default, so what each of the P parameters ACTUALLY got is
    # nowhere on disk unless this stage writes it.
    # ``level`` is which layer of global -> role -> explicit -> data-shrunk-by-n
    # resolved this entry, and it is the column to read: everything at `default`
    # is a width nobody has looked at.
    (out / "omega_provenance.csv").write_text(
        "name,omega_0,scale,level,role,prior_omega,data_omega,n_biological\n"
        + "".join(
            f"{e.name},{e.omega:.6g},{e.scale},{e.level},{e.role},"
            f"{'' if e.prior_omega is None else format(e.prior_omega, '.6g')},"
            f"{'' if e.data_omega is None else format(e.data_omega, '.6g')},"
            f"{'' if e.n_biological is None else e.n_biological}\n"
            for e in prov["omega_prov"]))

    inp = cfg.inputs
    write_meta(cfg, "prior", {
        "fingerprint": sha256_array(np.concatenate([
            prior.mu_0.ravel(), prior.L_sigma_1.ravel(),
            prior.omega_0.ravel(), prior.L_R.ravel()])),
        # Carried separately because the pool and the fit check exactly these
        # two, and a change in either is a change in what a patient IS.
        "omega_0_sha": sha256_array(prior.omega_0),
        "R_bp_sha": sha256_array(prior.L_R),
        "reads": {**{f"file:{k}": sha256_file(inp[k]) for k in
                     ("priors_csv", "submodel_priors", "derived_priors",
                      "omega_roles", "omega_axes", "omega_loadings")},
                  # Not read by build(), but recorded below, and a meta.json
                  # asserting hyperparameters the config no longer holds is a
                  # provenance record that lies. Seconds to redo.
                  "config:prior": sha256_config(cfg, "prior"),
                  "config:asserted": sha256_config(cfg, "asserted")},
        "n_params": prov["P"],
        "n_logit_margins": prov["n_logit"],
        "n_independent_patients": prov["n_independent"],
        "hyperparameters": dict(cfg.prior),
    })
    print(f"prior          {prov['P']} parameters, {prov['n_logit']} on a logit "
          f"margin, {prov['n_independent']} independent between patients")
    if prior.asserted:
        print(f"  asserted     {', '.join(prior.asserted)}"
              f"{'  (gated: ' + cfg.gated + ')' if cfg.gated else ''}")
    print(f"  -> {out}")
    return out


def load(cfg: Config):
    """The frozen prior. Every stage after 0 comes through here."""
    from vpop.ladder import read_meta
    from vpop.prior import read_prior

    read_meta(cfg, "prior")            # refuses with the stage to run
    return read_prior(cfg.out / "prior" / "prior.npz")
