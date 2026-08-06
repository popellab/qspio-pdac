#!/usr/bin/env python
"""The population fit on the PDAC corpus. Composition only.

Every piece this calls already exists in qsp-inference. What lives here is the
wiring that is specific to this corpus: which targets are fit, which arm each one
reads, and where the emulator and the generated observables are. Nothing in
qsp-inference is allowed to know any of that.

Run with ``--stage mechanism`` to build and check the forward map alone, which is
what the shapes below are for, before spending a NUTS run on it.

What this run reads
-------------------

Prior, all under ``--root``::

    parameters/pdac_priors.csv               271 rows, and the parameter order
    notes/calibration/submodel_priors.yaml   178 stage-1 posteriors, 66 correlated
    parameters/derived_priors.yaml           1 power-law child, k_CD8_T_vac_pro
    auxiliary_config.yaml                    the group prior on log R

Evidence::

    calibration_targets/<arm>/**/*.yaml      the 54 live targets, 138 rows
    calibration_targets/cohorts.yaml         n_c, the blocks, the source tags
    core/generated/observables.py            the readout bodies h_r composes

Artifacts, and neither is in the repo::

    artifacts/emulator/emulator_<arm>.pt     11 MB, from the cluster campaign
    artifacts/width_pool/                    120 MB, only for E_B

Where every number in the prior comes from
------------------------------------------

``vpop/fit.py`` samples five things and nothing else: ``mu``, ``s`` and
``u_raw``, ``a`` and ``b``, ``beta_raw``, ``log_R``. Only ``mu`` and ``log_R``
read anything outside this file.

``mu ~ N(mu_0, Sigma_1)``, eq:muprior. ``mu_0``, ``sd_1`` and ``L_R`` are the
median, the sd and the copula Cholesky of the composite prior the three files
above build. A row falls through to the CSV wherever the YAML does not cover it,
so the split is 178 fitted, 92 CSV, 1 derived. 83 of the 92 sit on six round
sigmas (1.0, 0.7, 0.5, 0.3, 1.5, 2.0), which are rubric defaults; the CSV has no
column that says which rows those are.

``log_R ~ N(log_R_0, sigma_R)``, eq:auxprior. One live member,
``R_total_to_free_IL10`` at ``ln(10)``, sigma 1.2, declared on the two Herremans
targets and priced on its group in ``auxiliary_config.yaml``.

Everything else is a constant of the draft. They are declared below and passed
to ``PopulationPrior`` explicitly rather than left to its defaults, so this file
states every number the fit assumes.

Four of those assumptions are not visible in the posterior, so read them here:

- ``mu``'s prior is Gaussian in log space whatever stage 1 found.
  ``build_prior`` keeps each marginal's median and sd, so a fitted posterior's
  shape reaches the campaign pool and the flat path but not this fit.
- ``omega_0`` is a rubric, one number per parameter, resolved by
  ``build_omega_center`` from the role table in ``workflows/omega_prior.py``
  against ``parameters/omega_priors.csv``: 172 at the global 0.35, 50 lumped at
  0.50, 18 patient traits at 0.70, 15 structural at 0.05, 12 packing limits at
  0.15, 4 material constants at 0.10. No entry was measured. Nothing in the corpus
  reports between-patient spread, so a width says what kind of thing a parameter
  is and nothing about what any source found. Each role names the warrant rather
  than the width, which is why ``patient_trait`` and ``lumped`` are separate roles
  at nearby numbers: one claims a clinician sees the variation, the other only
  that the model is too coarse to resolve it.
- ``scale`` is the margin each ``omega`` is a standard deviation on, and is
  orthogonal to the role. 16 parameters carry ``logit`` because they are bounded
  on (0, 1) and no lognormal width keeps a patient inside that bound; the rest are
  ``log``. ``mu`` stays on the log scale either way, so eq:muprior is untouched.
  Seven further parameters are bounded by something that is not 1 (cell packing, a
  fold-increase floor, a compartment volume) and have no margin here at all; the
  CSV header records why each is immaterial where it currently sits.
- ``L_R`` does two jobs: the epistemic correlation on ``mu``, and the
  between-patient correlation in eq:crn. Only 66 of the 271 carry one at all,
  so for the other 205 it asserts patients vary independently.
- ``f_apCAF_of_total`` and ``f_iCAF_of_non_apCAF`` are CSV ``Beta`` rows, refit
  as log-space normals by the loader, so their (0, 1) bound is not enforced.
"""
from __future__ import annotations

import argparse
import glob
import hashlib
import json
from dataclasses import replace
from pathlib import Path
from typing import Any, Dict, Optional

import numpy as np
import yaml

# The five arms, and the calibration-target directory each is fit from. They
# differ: the directory is the trial arm, the pool tag carries the source.
ARM_OF_DIR = {
    "baseline_no_treatment": "baseline_no_treatment",
    "clinical_progression": "clinical_progression",
    "gvax_neoadjuvant": "gvax_neoadjuvant_zheng2022",
    "gvax_nivo_neoadjuvant": "gvax_nivo_neoadjuvant_zheng2022",
    "gvax_nivo_urelumab_neoadjuvant": "gvax_nivo_urelumab_neoadjuvant_heumann2023",
}

# Readouts the reduce already composed, and the emitted column each one is. They
# bypass the observable body: tumor_doubling_time reads a patient-dependent last
# timepoint, so no fixed readout time expresses it and h_r cannot compose it.
PRECOMPOSED = {"tumor_doubling_time_PDAC_deriv001": "tumor_doubling_time"}

# eq:crn's omega_0 is not a constant here: it is one number per parameter, read
# from the role table in workflows/omega_prior.py and the deviations in
# parameters/omega_priors.csv. Nothing in this file names a width.
N_CLOUD = 2000        # patients per cloud, eq:crn
CRN_SEED = 20260804   # z is drawn once and frozen
N_BOOT = 2000         # resamples behind V^boot, eq:V
# V's own cloud, and much larger than the fit's. V is built once and outside the
# gradient, so its cost is a one-off 7s, while the fit's cloud is paid at every
# leapfrog step. At the fit's 2000 the per-row sd of V carries +/-9% of pure Monte
# Carlo noise seed to seed, with a worst row off by 2.4x; at 40000 that is +/-4%
# and 1.11x. Noise in an error bar is not conservative in either direction.
N_CLOUD_V = 40000
BOOT_SEED = 90210     # V is frozen, so its draw is too
N_DESIGN = 400        # replicates in a moment row's frozen bootstrap design
N_DIFF = 200          # clouds behind E_B, eq:Ec

# The draft's constants. Every one is a rubric number: none was derived from
# data, and none is estimated. They are listed together and passed explicitly so
# that a PopulationPrior default can never decide one of them, and so the set of
# things this fit assumes can be read in one place.
#
# TAU_S and SIGMA_B are the two ways the model can widen a scale row,
# eq:omegaassumed and eq:abprior. They enter additively, so the width gate reads
# a shortfall against their sum, which is why they are needed before the prior.
TAU_S = 0.3           # eq:omegaassumed, the global level of the spreads

# eq:omegaassumed, the pattern across parameters. Derived from the omega_0 role
# table rather than picked: u must not be able to move a parameter from one role
# to its neighbour, since the role is the only thing the corpus claims about that
# parameter's spread. The six-role table's log gaps are 0.336 (patient_trait /
# lumped), 0.357 (lumped / default), 0.847 (default / packing_limit), 0.405
# (packing_limit / material_constant) and 0.693 (material_constant / structural),
# so the narrowest is 0.336 and a quarter of it leaves four sd to the nearest
# boundary. Splitting `high` into patient_trait and lumped is what moved this:
# the other roles added at the same time are non-binding. Most of u is
# unidentified at any tau_u, so read the pooling factor before believing a width
# this moved; see the u_raw comment in vpop.fit.population_model.
TAU_U = 0.085
SIGMA_A = 0.5         # eq:abprior, additive discrepancy per Z column
SIGMA_B = 0.5         # eq:abprior, multiplicative
TAU_BETA = 0.15       # eq:betaprior, fixed rather than estimated
N_BETA = 0            # |S|. eq:betaprior centres beta, so a lone free species
                      # gives beta = 0 identically: declare the whole
                      # shared-denominator set, or none of it.

# Printed numbers that are not evidence, dropped by name rather than by widening
# SUPPORTED_STATS until nothing raises. row_specs refuses an entry matching no
# statistic, so a corpus edit cannot quietly re-admit one of these.
EXCLUDED_ROWS = (
    # Kiryu2021 reports median densities only. This interval was constructed in
    # the target itself, by assuming CV = 1.0 and reading percentiles off a
    # lognormal, so fitting it would return the assumption to omega as if a study
    # had measured it. The median row is real and is kept.
    ("treg_fraction_baseline_PDAC_deriv001", "ci95_lo"),
    ("treg_fraction_baseline_PDAC_deriv001", "ci95_hi"),
)


def load_targets(root: Path) -> tuple[Dict[str, Dict[str, Any]], Dict[str, str]]:
    """The live targets, and the arm each one reads.

    Keyed by target id rather than by file, since ``row_specs`` and ``build_Z``
    both index by it and a duplicate id would silently drop a readout.
    """
    targets: Dict[str, Dict[str, Any]] = {}
    arm_of: Dict[str, str] = {}
    for directory, arm in ARM_OF_DIR.items():
        pattern = str(root / "calibration_targets" / directory / "**" / "*.yaml")
        for path in sorted(glob.glob(pattern, recursive=True)):
            if "/excluded/" in path:
                continue
            doc = yaml.safe_load(Path(path).read_text())
            if not isinstance(doc, dict) or not isinstance(doc.get("observable"), dict):
                continue
            tid = doc.get("id") or doc.get("target_id") or Path(path).stem
            if tid in targets:
                raise KeyError(f"duplicate target id {tid!r} at {path}")
            targets[tid] = doc
            arm_of[tid] = arm
    return targets, arm_of


def auxiliary_prior(root: Path, targets, readouts):
    """``(names, log_R_0, sigma_R)`` for eq:auxprior, from the targets that use them.

    Members are declared on the targets and their prior on the group, so both are
    read rather than listed here. Only groups a live readout actually references
    are returned: the config carries parked ones whose targets are excluded.
    """
    config = yaml.safe_load((root / "auxiliary_config.yaml").read_text())
    groups = config.get("groups") or {}

    group_of: Dict[str, str] = {}
    for r in readouts:
        for entry in ((targets[r].get("observable") or {})
                      .get("auxiliary_parameters") or []):
            name, group = entry["name"], entry.get("group")
            if group not in groups:
                raise KeyError(
                    f"{r} declares auxiliary {name!r} in group {group!r}, which "
                    f"auxiliary_config.yaml does not define"
                )
            if group_of.setdefault(name, group) != group:
                raise ValueError(f"auxiliary {name!r} declared in two groups")

    names = sorted(group_of)
    log_R_0, sigma_R = [], []
    for name in names:
        base = groups[group_of[name]]["base_prior"]
        if base.get("distribution") != "lognormal":
            raise ValueError(
                f"{name}: eq:auxprior is normal on log R, so the group's base "
                f"prior must be lognormal, not {base.get('distribution')!r}"
            )
        log_R_0.append(float(base["mu"]))
        sigma_R.append(float(base["sigma"]))
    return tuple(names), np.array(log_R_0), np.array(sigma_R)


def load_observables(root: Path):
    """The generated module, imported by path rather than installed."""
    import importlib.util

    path = root / "core/generated/observables.py"
    if not path.exists():
        raise SystemExit(f"{path} missing; run `make refresh-observables` in pdac-build")
    spec = importlib.util.spec_from_file_location("pdac_observables", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def reorder_arm(arm: Dict[str, Any], param_names) -> Dict[str, Any]:
    """Permute one arm's inputs into ``param_names`` order.

    ``train_emulator`` sorts the parquet's ``param:`` columns, so a surrogate's
    input order is alphabetical while the prior's is the CSV's. Permuting the
    standardisation and the first layer's columns is exact and leaves the rest of
    the network alone, which is cheaper and safer than retraining to fix an order.
    """
    have = list(arm["param_names"])
    if have == list(param_names):
        return arm
    if set(have) != set(param_names):
        missing = sorted(set(param_names) - set(have))
        raise ValueError(
            f"emulator was trained on a different parameter set; "
            f"{len(missing)} absent, e.g. {missing[:5]}"
        )
    at = {name: i for i, name in enumerate(have)}
    perm = np.array([at[name] for name in param_names])
    weight, bias = arm["layers"][0]
    out = dict(arm)
    out["layers"] = [(weight[:, perm], bias), *arm["layers"][1:]]
    out["x_mu"] = arm["x_mu"][perm]
    out["x_sd"] = arm["x_sd"][perm]
    out["param_names"] = list(param_names)
    return out


def build_mechanism(root: Path, emulator_dir: Path, *, n_cloud: int = N_CLOUD,
                    crn_seed: int = CRN_SEED):
    """eq:crn through eq:readout, assembled. Returns the mechanism and its parts.

    There is no ``omega_0`` argument. A width is a claim about a named parameter,
    so it is read from the role table rather than passed: a caller who wants a
    different one edits the CSV, where the reason has to be written down next to
    it, and every run that reads the file gets the same answer.
    """
    import jax.numpy as jnp

    from qsp_inference.priors.inference_prior import PriorSpec
    from qsp_inference.vpop.assemble import prior_cholesky, scenario_table
    from qsp_inference.vpop.design import build_Z
    from qsp_inference.vpop.emulator import build_extra_fn, build_g_fn, load_arm
    from qsp_inference.vpop.predict import Mechanism
    from qsp_inference.vpop.readouts import build_h_fn

    from qsp_inference.vpop.readouts import NEEDS_TRAJECTORY

    # Sibling module, and this file is run both as a script (sys.path[0] is
    # workflows/) and imported by campaign/make_gcorr_pool.py, which puts
    # workflows/ on the path itself. Named here so either entry point resolves it.
    import sys
    _here = str(Path(__file__).resolve().parent)
    if _here not in sys.path:
        sys.path.insert(0, _here)
    from omega_prior import build_omega_center

    targets, arm_of = load_targets(root)
    # A trajectory functional needs a time vector and branches on the data, so it
    # cannot run under tracing. Dropped rather than approximated, and named, since
    # a readout that silently stops being fit is the failure this has to not have.
    dropped = sorted(set(targets) & NEEDS_TRAJECTORY - set(PRECOMPOSED))
    readouts = sorted(set(targets) - set(dropped))

    # L_R and the parameter order come from the same PriorSpec the emulator's
    # training pool was drawn from, so the surrogate is never evaluated off the
    # correlation it learned. prior_cholesky refuses a reordering for that reason.
    #
    # No vary_policy, matching campaign/make_pool.py. That is not an oversight to
    # tidy up: the policy pins by driving sigma to zero, and three of the four
    # parameters omega_priors.csv calls `high` are outside its vary list, so
    # adding it here would give a 0.70 between-patient width to directions the
    # pool never moved. Adding it to one side only is worse, since the emulator
    # and the prior would then disagree about which directions exist at all.
    prior_spec = PriorSpec(
        priors_csv=str(root / "parameters/pdac_priors.csv"),
        submodel_priors_yaml=str(root / "notes/calibration/submodel_priors.yaml"),
        derived_yaml=str(root / "parameters/derived_priors.yaml"),
        proposal_temperature=1.0,
    )
    L_R, param_names = prior_cholesky(prior_spec)
    P = len(param_names)

    # eq:crn's omega_0, one per parameter, in the same order as L_R. Every entry
    # is a rubric: build_omega_center resolves the role table against
    # parameters/omega_priors.csv and falls back to the global default, so a
    # parameter's width says what kind of thing it is and never what any data
    # measured. omega_prov is the resolved 271-row table, carried so the run can
    # write out what each parameter actually got; the short CSV records only the
    # deviations, and unaudited defaults are the failure mode there.
    omega_0, omega_prov = build_omega_center(list(param_names))

    # Which margin each omega is a standard deviation on. A quantity bounded on
    # (0,1) cannot be given a lognormal margin at any width without putting
    # patients outside its bound, so the scale is a property of the quantity and
    # not of how wide we think it is. Orthogonal to the role: phi_col_max keeps
    # its packing_limit width and changes only its margin.
    logit_mask = jnp.asarray([e.scale == "logit" for e in omega_prov])

    table = scenario_table(targets, arm_of, readouts)
    arms = {arm: reorder_arm(load_arm(emulator_dir / f"emulator_{arm}.pt"), param_names)
            for arm in table.arms()}

    obs = load_observables(root)
    # The emulator's targets are "species@time"; mapping a scenario onto its
    # columns is build_g_fn's job, and it raises on a missing one.
    species = list(obs.STATES)

    aux_order, log_R_0, sigma_R = auxiliary_prior(root, targets, readouts)

    g_fn = build_g_fn(arms, table.scenarios, species)
    pre = {r: n for r, n in PRECOMPOSED.items() if r in readouts}
    h_fn = build_h_fn(targets, readouts, species, obs.observables,
                      aux_order=aux_order, scenario_of=table.scenario_of,
                      precomposed=pre)
    extra_at = tuple(h_fn.needs_extra)
    extra_fn = build_extra_fn(arms, table.scenarios, extra_at) if extra_at else None

    z_design = build_Z(targets)
    Z = jnp.asarray(np.asarray(z_design.Z, dtype=float))
    if list(z_design.readouts) != list(readouts):
        # Z is indexed by readout, so a different order silently reassigns every
        # measurement effect to the wrong row.
        order = {r: i for i, r in enumerate(z_design.readouts)}
        Z = Z[jnp.asarray([order[r] for r in readouts])]

    # z is drawn once and frozen: eq:crn is a common-random-numbers construction,
    # so redrawing it per evaluation would make the likelihood stochastic and NUTS
    # would be sampling a different target at every step.
    z = jnp.asarray(np.random.default_rng(crn_seed).standard_normal((n_cloud, P)))

    mech = Mechanism(
        L_R=jnp.asarray(L_R), z=z, Z=Z, readouts=tuple(readouts),
        n_species=len(species), n_scenarios=table.n_scenarios,
        beta_species=jnp.zeros(0, dtype=int),   # n_beta = 0 to start, see notes
        g_fn=g_fn, h_fn=h_fn, extra_fn=extra_fn, extra_at=extra_at,
        logit=logit_mask,
    )
    return mech, dict(targets=targets, arm_of=arm_of, readouts=readouts,
                      emulator_dir=Path(emulator_dir),
                      table=table, param_names=param_names, species=species,
                      prior_spec=prior_spec, z_design=z_design,
                      omega_0=omega_0, omega_prov=omega_prov,
                      dropped=dropped, aux_order=aux_order,
                      log_R_0=log_R_0, sigma_R=sigma_R)


def plug_in(parts):
    """``(mu_0, omega_0, log_R_0)``: the no-discrepancy point eq:disc pivots on.

    The composite prior is fitted in the log domain, so a marginal's median is
    already ``log theta`` and needs no further log.
    """
    import jax.numpy as jnp

    from qsp_inference.priors.inference_prior import build_prior_pair

    pair = build_prior_pair(parts["prior_spec"], verbose=False)
    mu_0 = jnp.asarray(np.array([m.ppf(0.5) for m in pair.prior._marginals]))
    omega = jnp.asarray(parts["omega_0"])
    log_R = jnp.asarray(parts["log_R_0"]) if len(parts["aux_order"]) else None
    return mu_0, omega, log_R


def designs_of(specs, seed: int):
    """A frozen bootstrap design per moment row, keyed off the row's own label.

    sha256 and not hash(): Python salts string hashes per process, which would
    redraw every design on every run and quietly unfreeze what eq:V freezes.
    """
    import jax

    from qsp_inference.vpop.statistics import bootstrap_design

    out = {}
    for spec in specs:
        if spec.stat in ("sd", "se"):
            digest = hashlib.sha256(spec.label.encode()).digest()[:4]
            key = jax.random.PRNGKey(seed ^ int.from_bytes(digest, "big"))
            out[spec.label] = bootstrap_design(key, spec.n, n_boot=N_DESIGN)
    return out


def build_problem(root: Path, mech, parts, *, n_boot: int = N_BOOT,
                  n_cloud_v: int = N_CLOUD_V, seed: int = BOOT_SEED,
                  pool_dir: Optional[Path] = None, n_diff: int = N_DIFF):
    """eq:obs's fixed side: the rows, the blocks, ``V_B``, and ``T-hat``.

    ``V_B`` is ``V^boot_B`` alone unless ``pool_dir`` supplies the held-out
    simulator evaluations eq:Vsplit's ``E_B`` needs. Without it every error bar is
    too small, and by a factor that grows as the fit tightens the cloud.
    """
    import jax
    import jax.numpy as jnp

    from maple.core.calibration.cohort import load_cohorts

    from qsp_inference.vpop.covariance import assemble_V, bootstrap_V
    from qsp_inference.vpop.fit import Problem
    from qsp_inference.vpop.predict import quantile_mass_table, readout_cloud, \
        reference_levels
    from qsp_inference.vpop.resampling import block_draw_plan, restrict_plans
    from qsp_inference.vpop.rows import by_cohort, hard_rows_fn, row_specs

    registry = load_cohorts(root / "calibration_targets/cohorts.yaml")
    fit = {r: parts["targets"][r] for r in parts["readouts"]}
    n_of = {c.cohort_id: c.n_c for c in registry.cohorts}

    specs = row_specs(fit, n_of, exclude=EXCLUDED_ROWS)
    specs_by_cohort = by_cohort(specs)
    # The registry declares every cohort the corpus knows; a fit uses fewer.
    plans = restrict_plans(block_draw_plan(registry, fit), set(specs_by_cohort))

    mu_0, omega_0, log_R_0 = plug_in(parts)

    # c_r and V both come off their own cloud, independent of the fit's frozen z,
    # following the toy. Sharing one would make the finite-N fluctuation common to
    # tau and to the V that standardises its residual, which is a coupling with no
    # upside: another cloud is one forward pass.
    rng = np.random.default_rng(seed)
    shape = (n_cloud_v, mech.z.shape[1])
    mech_ref, mech_v = (replace(mech, z=jnp.asarray(rng.standard_normal(shape)))
                        for _ in range(2))
    refs = reference_levels(mu_0, omega_0, mech_ref, log_R_0=log_R_0)

    # V is frozen at the plug-in, where eq:disc is the identity, so the resampled
    # cloud is the readout cloud itself rather than a mapped one. Exponentiated
    # for the same reason tau_block is: hard_row reproduces the source's own
    # estimator, which ran on cells/mm^2 and not on their log.
    x = np.exp(np.asarray(
        readout_cloud(mu_0, omega_0, jnp.zeros(0), mech_v, log_R_0)))
    readout_of = {r: x[:, i] for i, r in enumerate(mech.readouts)}
    rows_fn = hard_rows_fn(specs_by_cohort, readout_of)

    v_boot = [bootstrap_V(p, rows_fn, rng, n_boot=n_boot, n_cloud=x.shape[0])
              for p in plans]

    designs = designs_of(specs, seed)
    mass_table = quantile_mass_table(specs_by_cohort, mech.z.shape[0])

    E = E_means = None
    if pool_dir is not None:
        from qsp_inference.vpop.covariance import emulator_E, statistic_diffs

        # The width the pool must be drawn at is the one V is frozen at. A pool
        # at prior width would understate E several-fold: the surrogate's error
        # against the sampling noise grows as the cloud tightens, from 0.55 at
        # c=1 to 19 at c=0.1, so this is not a detail of which rows to reuse.
        #
        # The pool's widths are global multipliers, one scatter for all 271, so a
        # per-parameter omega_0 has no exact row and the median stands in. That is
        # a real approximation and it is bounded: it is exact on every parameter
        # at the default and wrong on the 12 the role table moved, which are drawn
        # at 0.35 rather than at their own width. E is therefore overstated on the
        # 8 tight ones and understated on the 4 wide ones. Closing it means
        # redrawing the pool per parameter, which is a simulation campaign.
        pool_width = round(float(np.median(parts["omega_0"])) / 0.70, 2)
        x_e, x_s, n_pool = pool_readouts(pool_dir, mech, parts, width=pool_width)
        diffs = statistic_diffs(x_e, x_s, plans, specs_by_cohort, refs, mech,
                                n_cloud=mech.z.shape[0], n_draw=n_diff, rng=rng,
                                designs=designs, mass_table=mass_table)
        k_of = {c: len(s) for c, s in specs_by_cohort.items()}
        E, E_means = emulator_E(plans, diffs, k_of)

        # The ratio the whole emulator question turns on: the surrogate's error
        # against the sampling noise it is added to, per row.
        r = np.concatenate([np.sqrt(np.diag(np.asarray(e)))
                            / np.maximum(np.sqrt(np.diag(np.asarray(v))), 1e-300)
                            for e, v in zip(E, v_boot)])
        n_off = int((np.asarray(parts["omega_0"])
                     != np.median(parts["omega_0"])).sum())
        print(f"  E_B from {n_pool} pool patients at width {pool_width} "
              f"(global; {n_off} parameters carry a different omega_0), "
              f"{n_diff} clouds")
        print(f"  sqrt(E)/sqrt(V^boot) per row: median {np.median(r):.2f}  "
              f"p90 {np.percentile(r, 90):.2f}  max {r.max():.2f}")
        print(f"  V inflated by a median factor of "
              f"{np.median(np.sqrt(1 + r ** 2)):.2f}")

    cov = assemble_V(plans, v_boot, E)

    problem = Problem(
        mech=mech, plans=plans, specs_by_cohort=specs_by_cohort, refs=refs,
        designs=designs, mass_table=mass_table,
    )
    observed = [
        jnp.asarray([np.log(s.value) if s.log else s.value
                     for c in p.cohort_ids for s in specs_by_cohort[c]])
        for p in plans
    ]
    return problem, cov, observed, specs, E_means


def pool_readouts(pool_dir: Path, mech, parts, *, width: float):
    """The width pool's readouts, ``(N, M)`` from the simulator and from the emulator.

    The same patients through both, which is what makes the difference the
    surrogate's error rather than two independent clouds' disagreement. A patient
    is kept only if every arm solved it, since one readout can contrast two arms.

    The pool carries no ``tumor_doubling_time``: it was reduced before that column
    existed. Rather than drop the readout, the emulator's value is handed to BOTH
    sides, so those rows difference to exactly zero and their ``E`` is a measured
    zero instead of a guess. Their ``V`` is understated by however large that
    error really is, and the caller is told.
    """
    import jax.numpy as jnp
    import pandas as pd

    from qsp_inference.vpop.emulator import arm_forward, load_arm

    meta = json.loads((pool_dir / "pool_meta.json").read_text())
    width_of = np.asarray(meta["width_of_row"], dtype=float)

    frames, keep = {}, None
    for arm in parts["table"].arms():
        df = pd.read_parquet(pool_dir / f"train_{arm}.parquet").set_index("sample_index")
        cols = [c for c in df.columns if c.startswith("sp:")]
        ok = (df["status"].to_numpy() == 0) & np.isfinite(
            df[cols].to_numpy(dtype=float)).all(axis=1)
        good = set(df.index[ok])
        keep = good if keep is None else (keep & good)
        frames[arm] = df

    idx = np.array(sorted(i for i in keep if width_of[i] == width))
    if len(idx) < 200:
        raise SystemExit(f"only {len(idx)} patients solved in every arm at width "
                         f"{width}; E_B would be noise")

    # The parquet sorts its param columns; the prior uses the CSV's order, and
    # the emulator was reordered to match the prior, so the pool must be too.
    any_df = next(iter(frames.values()))
    p_cols = sorted(c for c in any_df.columns if c.startswith("param:"))
    at = {c[6:]: k for k, c in enumerate(p_cols)}
    perm = np.array([at[n] for n in parts["param_names"]])
    log_theta = jnp.asarray(
        np.log(any_df.loc[idx, p_cols].to_numpy(dtype=float))[:, perm])

    arms = {a: reorder_arm(load_arm(parts["emulator_dir"] / f"emulator_{a}.pt"),
                           parts["param_names"]) for a in parts["table"].arms()}

    sim, emu = [], []
    for arm, t in parts["table"].scenarios:
        want = [f"sp:{s}@{t:g}" for s in parts["species"]]
        missing = [c for c in want if c not in frames[arm].columns]
        if missing:
            raise SystemExit(f"{arm} pool lacks {missing[:3]}; re-reduce it")
        sim.append(jnp.asarray(frames[arm].loc[idx, want].to_numpy(dtype=float)))
        y = arm_forward(arms[arm], log_theta)
        order = {n: i for i, n in enumerate(arms[arm]["target_names"])}
        emu.append(y[:, jnp.asarray([order[f"{s}@{t:g}"] for s in parts["species"]])])

    # One extra channel, shared, so the precomposed rows carry no difference.
    extra = None
    if mech.extra_at:
        from qsp_inference.vpop.emulator import build_extra_fn
        fn = build_extra_fn(arms, parts["table"].scenarios, mech.extra_at)
        extra = {(s, n): fn(log_theta, s, n) for s, n in mech.extra_at}

    log_R_0 = jnp.asarray(parts["log_R_0"]) if len(parts["aux_order"]) else None
    args = (log_R_0,) if extra is None else (log_R_0, extra)
    return (mech.h_fn(jnp.stack(emu), *args),
            mech.h_fn(jnp.stack(sim), *args),
            len(idx))


def residual_report(problem, cov, observed, specs, parts, mu, omega, log_R=None):
    """Standardised residuals at one ``phi``, grouped by what could explain them.

    The point of the pinned run. eq:disc is off, so nothing has absorbed anything
    and the residual is the model's own error. If it sorts by assay or by readout
    kind, a measurement term is earned and can be added back naming the mechanism.
    If it sorts by biology, no measurement model reaches it.
    """
    import jax.numpy as jnp

    from qsp_inference.vpop.predict import tau_all

    zero = jnp.zeros(problem.mech.Z.shape[1])
    tau = tau_all(mu, omega, zero, zero, jnp.zeros(0), problem.plans,
                  problem.specs_by_cohort, problem.refs, problem.mech,
                  log_R=log_R, designs=problem.designs,
                  mass_table=problem.mass_table)

    Zn = np.asarray(problem.mech.Z)
    cols = list(parts["z_design"].columns)
    col_of = {r: i for i, r in enumerate(problem.mech.readouts)}

    rows = []
    for plan, t, T, V in zip(problem.plans, tau, observed, cov.V):
        sd = np.sqrt(np.diag(np.asarray(V)))
        t, T = np.asarray(t), np.asarray(T)
        at = 0
        for cid in plan.cohort_ids:
            for s in problem.specs_by_cohort[cid]:
                tags = [cols[j] for j in np.flatnonzero(Zn[col_of[s.target_id]])
                        if cols[j] != "intercept"]
                rows.append({"label": s.label, "z": (T[at] - t[at]) / sd[at],
                             "scale": s.is_scale, "tags": tags or ["(none)"]})
                at += 1
    return rows


def print_residuals(rows, title):
    z = np.array([r["z"] for r in rows])
    print(f"\n{title}")
    print(f"  {len(z)} rows: median z {np.median(z):+.2f}  mean {z.mean():+.2f}  "
          f"|z|>3 {int((abs(z) > 3).sum())}  max|z| {np.abs(z).max():.1f}")

    # A group whose residuals share a sign is a group with a common cause. Scatter
    # within a group is not; that is the mechanism disagreeing row by row.
    groups = {}
    for r in rows:
        for tag in r["tags"]:
            groups.setdefault(tag, []).append(r["z"])
    print(f"  {'group':<44}{'n':>4}{'median z':>10}{'mean':>8}{'sd':>8}")
    for tag, v in sorted(groups.items(), key=lambda kv: -abs(np.median(kv[1]))):
        v = np.array(v)
        print(f"  {tag:<44}{len(v):>4}{np.median(v):>+10.2f}"
              f"{v.mean():>+8.2f}{v.std():>8.2f}")
    for nm, m in [("scale rows", True), ("location rows", False)]:
        v = np.array([r["z"] for r in rows if r["scale"] is m])
        print(f"  {nm:<44}{len(v):>4}{np.median(v):>+10.2f}"
              f"{v.mean():>+8.2f}{v.std():>8.2f}")


def build_prior(parts, mech, *, pinned: bool = False):
    """eq:muprior through eq:auxprior for this corpus. Assembly, not specification.

    Every number here comes from the files or the constants the module docstring
    lists, and this function only reduces them: a marginal to its median and its
    sd, the copula to its Cholesky. That reduction is the one that makes ``mu``'s
    prior Gaussian, and it is why a fitted marginal's shape stops here.

    ``Sigma_1`` is the stage-1 composite covariance on the log scale, so
    ``L_sigma_1`` is the marginals' own log sds against the copula's correlation.
    Every width is assumed: the draft's nine measured ones are not yet declared,
    and claiming a width is measured when it is not would narrow ``omega``.
    """
    import jax.numpy as jnp

    from qsp_inference.priors.inference_prior import build_prior_pair
    from qsp_inference.vpop.assemble import prior_cholesky
    from qsp_inference.vpop.fit import PopulationPrior

    pair = build_prior_pair(parts["prior_spec"], verbose=False)
    mu_0 = np.array([m.ppf(0.5) for m in pair.prior._marginals])
    sd_1 = np.array([m.std() for m in pair.prior._marginals])
    L_R, _ = prior_cholesky(parts["prior_spec"])

    return PopulationPrior(
        mu_0=jnp.asarray(mu_0),
        L_sigma_1=jnp.asarray(sd_1[:, None] * np.asarray(L_R)),
        omega_0=jnp.asarray(parts["omega_0"]),
        # Stated rather than defaulted: no width is measured, so eq:omegameas is
        # off and tau_omega_measured decides nothing. submodel_priors.yaml has no
        # population block for it to read even once the draft's nine are declared.
        measured=(),
        tau_s=TAU_S, tau_u=TAU_U,
        sigma_a=SIGMA_A, sigma_b=SIGMA_B,
        tau_beta=TAU_BETA,
        dim_z=int(mech.Z.shape[1]),
        n_beta=N_BETA,
        log_R_0=jnp.asarray(parts["log_R_0"]),
        sigma_R=jnp.asarray(parts["sigma_R"]),
        # u is not pinned by the diagnostic arm: tau_u already says how far the
        # pattern may move, and a flag would assert it a second time.
        pin_discrepancy=pinned, pin_aux=pinned,
    ), sd_1


def main() -> None:
    # The summary line only. The docstring's provenance sections are for a reader
    # of the file, and argparse would reflow them into unreadable help text.
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--root", type=Path, default=Path.cwd())
    ap.add_argument("--emulator-dir", type=Path, default=None)
    ap.add_argument("--stage",
                    choices=("mechanism", "problem", "gate", "map", "pinned"),
                    default="mechanism")
    ap.add_argument("--map-steps", type=int, default=800)
    ap.add_argument("--map-lr", type=float, default=5e-2)
    ap.add_argument("--n-cloud", type=int, default=N_CLOUD)
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
    ap.add_argument("--n-diff", type=int, default=N_DIFF)
    ap.add_argument("--pool-dir", type=Path, default=None,
                    help="width pool for eq:Vsplit's E_B; defaults to "
                         "artifacts/width_pool")
    ap.add_argument("--no-E", action="store_true",
                    help="V = V^boot alone. Every error bar is then too small.")
    args = ap.parse_args()

    # Before any array is made. The Beta kernel differences a CDF across cloud
    # members, so each mass is order 1/N and float32 loses it.
    import jax

    jax.config.update("jax_enable_x64", True)

    emulator_dir = args.emulator_dir or args.root / "artifacts/emulator"
    mech, parts = build_mechanism(args.root, emulator_dir, n_cloud=args.n_cloud)

    print(f"targets        {len(parts['targets'])}")
    print(f"readouts       {mech.n_readouts}")
    if parts["dropped"]:
        print(f"  DROPPED      {parts['dropped']} (trajectory functional, not fit)")
    print(f"parameters     {len(parts['param_names'])}")
    print(f"species        {mech.n_species}")
    print(f"scenarios      {mech.n_scenarios}  {list(parts['table'].scenarios)}")
    print(f"arms           {len(parts['table'].arms())}")
    print(f"Z              {tuple(mech.Z.shape)}  cols {list(parts['z_design'].columns)}")
    print(f"cloud          {tuple(mech.z.shape)}")
    print(f"auxiliary      {list(parts['aux_order'])}")
    print(f"precomposed    {list(mech.extra_at)}")

    # A forward evaluation at the prior centre, which is the cheapest thing that
    # exercises g_fn, h_fn and the scenario indexing together.
    import jax.numpy as jnp

    from qsp_inference.priors.inference_prior import build_prior_pair
    from qsp_inference.vpop.predict import readout_cloud

    pair = build_prior_pair(parts["prior_spec"], verbose=False)
    mu_0 = jnp.asarray(np.array([m.ppf(0.5) for m in pair.prior._marginals]))
    omega = jnp.asarray(parts["omega_0"])
    log_R = jnp.asarray(parts["log_R_0"]) if len(parts["aux_order"]) else None
    x = readout_cloud(mu_0, omega, jnp.zeros(0), mech, log_R=log_R)
    finite = np.isfinite(np.asarray(x))
    print(f"\nreadout cloud  {tuple(x.shape)}  finite {finite.mean():.1%}")
    bad = [parts["readouts"][j] for j in np.flatnonzero(~finite.all(axis=0))]
    if bad:
        print(f"  non-finite readouts ({len(bad)}): {bad[:8]}")

    # omega_priors.csv lists only the deviations, so a default is silent there and
    # a wrong one is invisible. Print the resolved table's non-default half and the
    # count that fell through, which is the number an audit has to accept on faith.
    prov = parts["omega_prov"]
    named = [e for e in prov if e.level != "global_default"]
    print(f"\nomega_0 (eq:crn), from the role table: {len(prov) - len(named)} of "
          f"{len(prov)} at the global default")
    for e in sorted(named, key=lambda e: -e.omega):
        print(f"  {e.name[:44]:<44} {e.omega:>5.2f}  {e.role} ({e.level})")

    if args.stage == "mechanism":
        return

    pool_dir = args.pool_dir or args.root / "artifacts/width_pool"
    if args.no_E:
        pool_dir = None
    elif not pool_dir.exists():
        raise SystemExit(
            f"{pool_dir} missing, so eq:Vsplit's E_B cannot be built and every "
            f"error bar would be too small. Fetch the width pool, or pass --no-E "
            f"to proceed with V^boot alone and know that you have."
        )
    problem, cov, observed, specs, E_means = build_problem(
        args.root, mech, parts, n_boot=args.n_boot, pool_dir=pool_dir,
        n_diff=args.n_diff)
    scale = sum(s.is_scale for s in specs)
    assumed = sum(not s.convention_recorded for s in specs if s.stat == "quantile")
    print(f"\nrows           {len(specs)}  ({scale} scale, {len(specs) - scale} location)")
    print(f"  order-statistic rows on an assumed convention: {assumed}")
    print(f"cohorts        {len(problem.specs_by_cohort)} of "
          f"{len({s.cohort_id for s in specs})} reporting")
    print(f"blocks         {len(problem.plans)}")
    for plan, V in zip(problem.plans, cov.V):
        joint = sum(g.is_joint for g in plan.groups)
        print(f"  {V.shape[0]:3d}x{V.shape[0]:<3d} {'joint ' if joint else '      '}"
              f"{'+'.join(plan.cohort_ids)}")
    if cov.unhonoured:
        print(f"  UNHONOURED   {list(cov.unhonoured)} (shared patients, uncounted; "
              f"those off-diagonals are zero and V understates them)")
    print(f"designs        {len(problem.designs)} moment rows on a frozen design")

    if E_means is None:
        print("\nV = V^boot only; eq:Vsplit's E_B is NOT included, so every error "
              "bar below is too small")
    else:
        print("\nV = V^boot + E_B  (eq:Vsplit)")
    for i, (plan, V, T) in enumerate(zip(problem.plans, cov.V, observed)):
        sd = np.sqrt(np.diag(V))
        extra = ("" if E_means is None
                 else f"  |dbar| med {np.median(np.abs(E_means[i])):9.3g}")
        print(f"  {'+'.join(plan.cohort_ids)[:40]:40s} "
              f"sd med {np.median(sd):9.3g}  T-hat med {np.median(np.abs(T)):9.3g}"
              f"{extra}")

    if args.stage == "problem":
        return

    from qsp_inference.vpop.gates import width_gate

    mu_0, omega_0, log_R_0 = plug_in(parts)
    gate = width_gate(problem, cov, observed, mu_0, omega_0,
                      tau_s=TAU_S, sigma_b=SIGMA_B, log_R_0=log_R_0)

    om0 = np.asarray(parts["omega_0"])
    roles = {}
    for e in parts["omega_prov"]:
        roles[e.role] = roles.get(e.role, 0) + 1
    print(f"\nwidth gate at phi_0 (eq:ratio), omega_0 median {np.median(om0):.2f}, "
          + ", ".join(f"{n} {r}" for r, n in sorted(roles.items(), key=lambda kv: -kv[1])))
    print("  V rests entirely on the predicted cloud, so this is the only check "
          "on it")
    print(f"    {'row':<46}{'n_c':>6}{'shortfall':>11}{'z':>8}")
    for r in sorted(gate.rows, key=lambda r: -abs(r.z))[:10]:
        print(f"  {'*' if r.derived else ' '} {r.label[:46]:<46}"
              f"{r.n:>6}{r.shortfall:>11.3f}{r.z:>8.2f}")
    # Printed and derived are counted apart because only the printed half is what
    # SCALE_STATS names, and the gate used to be that half alone. A corpus that
    # prints its spread as quartiles carries the same width, so excluding it made
    # the gate a sample of editorial style rather than of the corpus.
    der = sum(r.derived for r in gate.rows)
    print(f"  {len(gate.rows)} width rows ({len(gate.rows) - der} printed as a "
          f"width, {der} * differenced from a quantile pair) over "
          f"{len({r.cohort_id for r in gate.rows})} cohorts,")
    print(f"  mean shortfall {gate.mean_shortfall:+.3f} log units, "
          f"max |z| {gate.max_abs_z:.2f}")
    print(f"  the model widens through s and b_1; prior sd of their sum "
          f"{gate.budget:.2f},")
    print(f"  so the mean shortfall is {gate.prior_sd:.2f} prior sd of the "
          f"available widening.")
    print(f"  VERDICT: {gate.verdict}")

    if args.stage == "gate":
        return

    import time

    from qsp_inference.vpop.fit import population_model
    from qsp_inference.vpop.recovery import map_estimate

    pinned = args.stage == "pinned"
    prior, sd_1 = build_prior(parts, mech, pinned=pinned)
    if pinned:
        print("\nPINNED baseline: a = b = 0, u = 0, log R fixed. Free: mu and s.")
        print("  eq:disc is off, so a mismatch has nowhere to hide. Real assay")
        print("  bias therefore lands on mu: this diagnoses, it does not ship.")
        mu_p, om_p, lr_p = plug_in(parts)
        print_residuals(residual_report(problem, cov, observed, specs, parts,
                                        mu_p, om_p, lr_p),
                        "residuals at the prior centre, before fitting")
    print(f"\nMAP: {args.map_steps} Adam steps at lr {args.map_lr}, "
          f"from the prior mode")
    t0 = time.time()
    hat, neg_lp = map_estimate(population_model,
                               (prior, problem, cov.chol, observed),
                               steps=args.map_steps, lr=args.map_lr)
    print(f"  {time.time() - t0:.0f}s, -log p = {neg_lp:.1f}")

    # How far mu had to move, per parameter, in units of its own prior sd. This
    # is the mis-centring question in the metric that decides it: a shift the
    # prior already allows is not mis-centring, and one it does not is.
    shift = (np.asarray(hat["mu"]) - np.asarray(prior.mu_0)) / sd_1
    names = list(parts["param_names"])
    print(f"\n  mu shift, in prior sd:  median {np.median(np.abs(shift)):.2f}  "
          f"p90 {np.percentile(np.abs(shift), 90):.2f}  max {np.abs(shift).max():.2f}")
    print(f"  past 1 sd {int((np.abs(shift) > 1).sum())}, past 2 sd "
          f"{int((np.abs(shift) > 2).sum())}, of {len(shift)}")
    print("  largest movers:")
    for j in np.argsort(-np.abs(shift))[:10]:
        print(f"    {names[j][:44]:<44} {shift[j]:+6.2f} sd")

    # What the discrepancy took. gamma competing with mu is the failure mode:
    # a soaks up a mechanism error and the answer looks fine.
    a, b = np.asarray(hat["a"]), np.asarray(hat["b"])
    cols = list(parts["z_design"].columns)
    print(f"\n  a (gamma = Z a, log units), prior sd {prior.sigma_a}:")
    for j in np.argsort(-np.abs(a))[:5]:
        print(f"    {cols[j][:44]:<44} {a[j]:+6.2f}  = {np.exp(a[j]):5.2f}x")
    print(f"  b (log kappa = Z b), prior sd {prior.sigma_b}:")
    for j in np.argsort(-np.abs(b))[:3]:
        print(f"    {cols[j][:44]:<44} {b[j]:+6.2f}")
    om = np.asarray(hat["omega"])
    om0 = np.asarray(parts["omega_0"])
    print(f"\n  omega: median {np.median(om):.3f} against omega_0 median "
          f"{np.median(om0):.3f}  (x{np.median(om / om0):.2f} per parameter)")

    # How much of omega is the level and how much is the pattern. s is one number
    # the scale rows can speak to; u is one per parameter and mostly cannot be
    # identified, so a u that has not left zero is the expected reading and not a
    # failure. The honest statistic is the pooling factor, posterior sd of u_j
    # over tau_u, which needs samples: at the mode the displacement below is what
    # there is. Either way a width claim needs the parameter to appear here.
    u = np.asarray(hat["u_raw"])
    u = u - u.mean()                       # as build_omega centres it
    idx = list(prior.assumed)
    print(f"  s {float(hat['s']):+.3f} (prior sd {TAU_S}), so the level moved "
          f"x{np.exp(float(hat['s'])):.2f}")
    print(f"  u at the mode, in units of tau_u = {TAU_U}: median "
          f"{np.median(np.abs(u)) / TAU_U:.2f}, max {np.abs(u).max() / TAU_U:.2f}, "
          f"past 1 {int((np.abs(u) > TAU_U).sum())} of {len(u)}")
    for k in np.argsort(-np.abs(u))[:5]:
        print(f"    {names[idx[k]][:44]:<44} {u[k]:+6.3f}  "
              f"= x{np.exp(u[k]):4.2f} on its width")

    # Did the rows actually get better? The gate again, at the MAP.
    gate2 = width_gate(problem, cov, observed, hat["mu"], hat["omega"],
                       tau_s=TAU_S, sigma_b=SIGMA_B, log_R_0=hat.get("log_R"),
                       beta_free=jnp.zeros(0))
    print(f"\n  width rows at the MAP: mean shortfall {gate2.mean_shortfall:+.3f} "
          f"(was {gate.mean_shortfall:+.3f}), max |z| {gate2.max_abs_z:.2f} "
          f"(was {gate.max_abs_z:.2f})")

    if pinned:
        print_residuals(
            residual_report(problem, cov, observed, specs, parts, hat["mu"],
                            hat["omega"], hat.get("log_R")),
            "residuals at the MAP -- what no discrepancy term has touched")


if __name__ == "__main__":
    main()
