#!/usr/bin/env python
"""The population fit on the PDAC corpus. Composition only.

Every piece this calls already exists in qsp-inference. What lives here is the
wiring that is specific to this corpus: which targets are fit, which arm each one
reads, and where the emulator and the generated observables are. Nothing in
qsp-inference is allowed to know any of that.

Run with ``--stage mechanism`` to build and check the forward map alone, which is
what the shapes below are for, before spending a NUTS run on it.
"""
from __future__ import annotations

import argparse
import glob
import hashlib
import json
from dataclasses import replace
from pathlib import Path
from typing import Any, Dict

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

OMEGA_0 = 0.35        # eq:crn, the prior centre of the spreads. See notes below.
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

# The two ways the model can widen a scale row, eq:omegaassumed and eq:abprior.
# They enter additively, so the width gate reads a shortfall against their sum.
# PopulationPrior carries the same defaults; kept here so the gate can run first.
TAU_S = 0.3
SIGMA_B = 0.5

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
                    crn_seed: int = CRN_SEED, omega_0: float = OMEGA_0):
    """eq:crn through eq:readout, assembled. Returns the mechanism and its parts."""
    import jax.numpy as jnp

    from qsp_inference.priors.inference_prior import PriorSpec
    from qsp_inference.vpop.assemble import prior_cholesky, scenario_table
    from qsp_inference.vpop.design import build_Z
    from qsp_inference.vpop.emulator import build_extra_fn, build_g_fn, load_arm
    from qsp_inference.vpop.predict import Mechanism
    from qsp_inference.vpop.readouts import build_h_fn

    from qsp_inference.vpop.readouts import NEEDS_TRAJECTORY

    targets, arm_of = load_targets(root)
    # A trajectory functional needs a time vector and branches on the data, so it
    # cannot run under tracing. Dropped rather than approximated, and named, since
    # a readout that silently stops being fit is the failure this has to not have.
    dropped = sorted(set(targets) & NEEDS_TRAJECTORY - set(PRECOMPOSED))
    readouts = sorted(set(targets) - set(dropped))

    # L_R and the parameter order come from the same PriorSpec the emulator's
    # training pool was drawn from, so the surrogate is never evaluated off the
    # correlation it learned. prior_cholesky refuses a reordering for that reason.
    prior_spec = PriorSpec(
        priors_csv=str(root / "parameters/pdac_priors.csv"),
        submodel_priors_yaml=str(root / "notes/calibration/submodel_priors.yaml"),
        derived_yaml=str(root / "parameters/derived_priors.yaml"),
        proposal_temperature=1.0,
    )
    L_R, param_names = prior_cholesky(prior_spec)
    P = len(param_names)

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
    )
    return mech, dict(targets=targets, arm_of=arm_of, readouts=readouts,
                      table=table, param_names=param_names, species=species,
                      prior_spec=prior_spec, z_design=z_design, omega_0=omega_0,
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
    omega = jnp.full(mu_0.shape, parts["omega_0"])
    log_R = jnp.asarray(parts["log_R_0"]) if len(parts["aux_order"]) else None
    return mu_0, omega, log_R


def build_problem(root: Path, mech, parts, *, n_boot: int = N_BOOT,
                  n_cloud_v: int = N_CLOUD_V, seed: int = BOOT_SEED):
    """eq:obs's fixed side: the rows, the blocks, ``V_B``, and ``T-hat``.

    ``V_B`` is ``V^boot_B`` alone. eq:Vsplit's ``E_B`` needs simulator calls near
    the current ``mu`` and is not wired, so ``V`` is understated by roughly the
    factor measured at ``c = 0.5``. Stated here rather than left to be discovered.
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
    from qsp_inference.vpop.statistics import bootstrap_design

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
    cov = assemble_V(plans, v_boot)

    # A moment row has no closed form, so it rides a frozen design. Keyed off the
    # row's own label, so adding a row never shifts another's draw. sha256 and not
    # hash(): Python salts string hashes per process, which would redraw every
    # design on every run and quietly unfreeze what eq:V freezes.
    designs = {}
    for spec in specs:
        if spec.stat in ("sd", "se"):
            digest = hashlib.sha256(spec.label.encode()).digest()[:4]
            key = jax.random.PRNGKey(seed ^ int.from_bytes(digest, "big"))
            designs[spec.label] = bootstrap_design(key, spec.n, n_boot=N_DESIGN)

    problem = Problem(
        mech=mech, plans=plans, specs_by_cohort=specs_by_cohort, refs=refs,
        designs=designs,
        # Sized on the fit's cloud, not V's: the table is what tau evaluates on.
        mass_table=quantile_mass_table(specs_by_cohort, mech.z.shape[0]),
    )
    observed = [
        jnp.asarray([np.log(s.value) if s.log else s.value
                     for c in p.cohort_ids for s in specs_by_cohort[c]])
        for p in plans
    ]
    return problem, cov, observed, specs


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, default=Path.cwd())
    ap.add_argument("--emulator-dir", type=Path, default=None)
    ap.add_argument("--stage", choices=("mechanism", "problem", "gate"),
                    default="mechanism")
    ap.add_argument("--n-cloud", type=int, default=N_CLOUD)
    ap.add_argument("--n-boot", type=int, default=N_BOOT)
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
    omega = jnp.full(mu_0.shape, parts["omega_0"])
    log_R = jnp.asarray(parts["log_R_0"]) if len(parts["aux_order"]) else None
    x = readout_cloud(mu_0, omega, jnp.zeros(0), mech, log_R=log_R)
    finite = np.isfinite(np.asarray(x))
    print(f"\nreadout cloud  {tuple(x.shape)}  finite {finite.mean():.1%}")
    bad = [parts["readouts"][j] for j in np.flatnonzero(~finite.all(axis=0))]
    if bad:
        print(f"  non-finite readouts ({len(bad)}): {bad[:8]}")

    if args.stage == "mechanism":
        return

    problem, cov, observed, specs = build_problem(args.root, mech, parts,
                                                  n_boot=args.n_boot)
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

    # V is V^boot alone: eq:Vsplit's E_B needs simulator calls near mu and is not
    # wired, so this understates V by roughly the factor measured at c = 0.5.
    print("\nV = V^boot only; eq:Vsplit's E_B is NOT included")
    for plan, V, T in zip(problem.plans, cov.V, observed):
        sd = np.sqrt(np.diag(V))
        print(f"  {'+'.join(plan.cohort_ids)[:44]:44s} "
              f"sd med {np.median(sd):9.3g}  T-hat med {np.median(np.abs(T)):9.3g}")

    if args.stage == "problem":
        return

    from qsp_inference.vpop.gates import width_gate

    mu_0, omega_0, log_R_0 = plug_in(parts)
    gate = width_gate(problem, cov, observed, mu_0, omega_0,
                      tau_s=TAU_S, sigma_b=SIGMA_B, log_R_0=log_R_0)

    print(f"\nwidth gate at phi_0 (eq:ratio), omega_0 = {parts['omega_0']}")
    print("  V rests entirely on the predicted cloud, so this is the only check "
          "on it")
    print(f"  {'row':<44}{'n_c':>6}{'shortfall':>11}{'z':>8}")
    for r in sorted(gate.rows, key=lambda r: -abs(r.z))[:10]:
        print(f"  {r.label[:44]:<44}{r.n:>6}{r.shortfall:>11.3f}{r.z:>8.2f}")
    print(f"  {len(gate.rows)} width rows, mean shortfall "
          f"{gate.mean_shortfall:+.3f} log units, max |z| {gate.max_abs_z:.2f}")
    print(f"  the model widens through s and b_1; prior sd of their sum "
          f"{gate.budget:.2f},")
    print(f"  so the mean shortfall is {gate.prior_sd:.2f} prior sd of the "
          f"available widening.")
    print(f"  VERDICT: {gate.verdict}")


if __name__ == "__main__":
    main()
