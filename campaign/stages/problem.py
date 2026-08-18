"""Stage 7. The rows, the blocks, and ``V``. eq:V, eq:Ec, eq:Vsplit.

The fixed side of eq:post: what was printed, who is drawn with whom, and how much
the residual is allowed to be off by. Everything here is frozen at the PLUG-IN,
where eq:disc is the identity, and none of it is differentiated.

``V_B = V^boot_B + E_B``, and the two halves answer different questions.
``V^boot_B`` is how much a study's own statistic would move if it had enrolled a
different ``n_c`` patients from the same population. ``E_B`` is how wrong the
surrogate is, carried through to the same statistics rather than measured on the
readouts and expanded -- a per-readout error does not map to a per-statistic one,
and a quantile row and a width row do not feel it alike. Without ``E_B`` every
error bar is too small, by a factor that grows as the fit tightens the cloud.

**``E_B`` reads the pool's SCORING BLOCK, and that is the whole of its
bookkeeping.** The driver this replaces kept a separate width pool and about
ninety lines guarding it: that it was drawn under this ``omega_0``, under this
``R_bp``, at the right mixture component, and that ``mu_0`` had not drifted out of
its coverage since. Every one of those guards existed because the pool was an
artifact nobody tracked, and each had a failure behind it -- one refit moved
``k_PSC_to_iCAF`` 28 pool-sd while every hash still passed, the emulator
extrapolated to 1e200, and NaN reached the Jacobian three steps later.

Here the pool is a rung. ``reads: {stage:pool}`` in ``meta.json`` says this
artifact was built over that draw, and the ladder refuses a stale one before this
stage runs at all. So the guards are one line, and they are stronger: they cover
any change to the pool, not the four somebody thought to hash.

What does NOT go away is which rows to measure it on. The scoring block is drawn
iid from the same law rather than carved out of the design, so the surrogate
never trained on it; differencing on design rows would measure its FIT and
``E_B`` would come out optimistic. Half the block sits at mixture component 0,
the operating point, and only those rows are used: the surrogate's error against
the sampling noise grows sharply as the cloud tightens -- 0.55 at the pool's full
width against 19 at a tenth of it -- so the width ``E_B`` is measured at is not a
detail of which rows were convenient.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

from campaign.config import Config
from vpop.ladder import (read_meta, sha256_array, sha256_config, stage_dir,
                         write_meta)
from campaign.stages import mechanism as mechanism_stage
from campaign.stages import pool as pool_stage
from campaign.stages import train as train_stage

__all__ = ["build", "fit_spec", "load", "run"]

#: ``V``'s own cloud, much larger than the fit's. ``V`` is built once and outside
#: the gradient, so its cost is a one-off; the fit's cloud is paid at every
#: leapfrog step. At the fit's 2000 the per-row sd of ``V`` carries +/-9% of pure
#: Monte Carlo noise seed to seed, with a worst row off by 2.4x; at 40000 that is
#: +/-4% and 1.11x. Noise in an error bar is not conservative in either direction.
N_CLOUD_V = 40000

#: ``V`` is frozen, so its draw is too.
BOOT_SEED = 90210

#: Replicates behind one row's frozen bootstrap design, eq:V. Not the corpus's
#: ``n``, which is the study's patient count and comes off the row.
N_DESIGN = 400

#: Fewest held-out patients ``E_B`` will be estimated from. Below this the
#: covariance of the differences is mostly its own sampling error, and inflating
#: ``V`` by noise is not the conservative direction either.
MIN_POOL = 200


def _plug_in(prior, aux):
    """``(mu_0, omega_0, log_R_0)``: the no-discrepancy point eq:disc pivots on.

    ``prior.mu_0`` is already in the coordinate ``apply_margins`` reads -- stage 0
    moved the bounded parameters through ``logit_median_coords`` -- so nothing is
    transformed here. It used to be, in two places that could disagree, and they
    did: the raw median put ``phi_col_max`` at 0.425 against the 0.738 the sampler
    used, so ``c_r`` pivoted and every residual was standardised at a point the
    fit never occupies.

    ``log_R_0`` is eq:auxprior's centre, not zero: ``log R`` is a declared
    conversion sitting at its prior mean.
    """
    import jax.numpy as jnp

    return (jnp.asarray(prior.mu_0), jnp.asarray(prior.omega_0),
            jnp.asarray(aux) if len(aux) else None)


def fit_spec(cfg: Config, parts, *, mu_basis=None, u_basis=None):
    """eq:muprior through eq:auxprior as a :class:`~vpop.model.fit.FitSpec`.

    The other half of the fixed side, and it lives here rather than in stage 9
    because stage 8 needs it too: a basis is a sensitivity of the model, so it
    has to be taken through the same spec the fit will sample. Building one in
    each stage is how the basis comes to describe a map nobody fits.

    ``mu_0``, ``L_sigma_1`` and ``omega_0`` are NOT passed: they come off the
    Prior, which is what the pool was drawn around, and ``for_fit`` refuses a
    second copy. Everything else is a rubric number this project asserts, and
    every one of them is in ``campaign.yaml`` where a reader can see it.
    """
    import numpy as np

    hyper = cfg.prior
    return parts["prior"].for_fit(
        tau_s=float(hyper["tau_s"]), tau_u=float(hyper["tau_u"]),
        sigma_a=float(hyper["sigma_a"]), sigma_b=float(hyper["sigma_b"]),
        tau_beta=float(hyper["tau_beta"]),
        # |S| = 0. eq:betaprior centres beta, so a lone free species gives
        # beta = 0 identically: declare the whole shared-denominator set or none.
        n_beta=0,
        dim_a=int(parts["dim_a"]), dim_b=int(parts["dim_b"]),
        log_R_0=np.asarray(parts["log_R_0"], dtype=float),
        sigma_R=np.asarray(parts["sigma_R"], dtype=float),
        # eq:disc on. Pinned it is the falsifiable baseline, which diagnoses and
        # does not ship: with the layer off a mismatch has nowhere to hide, and
        # real assay bias then lands on mu.
        pin_discrepancy=False,
        pin_aux=False,
        # R_total_to_free_IL10 is a total:free ratio, so it is at least 1 and
        # log R at least 0. Its prior N(ln 10, 1.2) puts 2.75% of its mass below
        # that, which once let a sampler reach log R = -2.687: a free pool larger
        # than the total it is part of. Bounded in the coordinate rather than by
        # a -inf factor, which NUTS meets as a divergence rather than a wall.
        log_R_low=np.zeros(len(parts["log_R_0"])) if len(parts["log_R_0"]) else None,
        mu_basis=mu_basis,
        # The widths get a span for the same reason the centre does; see the
        # basis stage. FitSpec refuses u_basis beside fix_omega, which is the
        # coordinate-wise reduction of the same block, so the diameter's width
        # is held by the basis and not by a fix list.
        u_basis=u_basis,
    )


def study_of_cohort(cohort_ids) -> dict[str, str]:
    """``cohort -> study``. eq:studyeff indexes the trial, not the arm.

    Arms of one trial share a lab, a protocol and a patient stream, so their
    levels move together, and a study effect giving each arm its own offset would
    absorb the treatment contrast the arms exist to measure.

    This corpus names cohorts ``<author><year>_<arm>``, so the study is the
    leading token: ``li2022_baseline``, ``li2022_arm_a`` and ``li2022_arm_b`` are
    one study. That convention is this project's, which is why the rule is here
    and not in vpop -- :func:`~vpop.model.blocks.study_effect` takes the mapping.
    """
    return {c: c.split("_")[0] for c in cohort_ids}


def _pool_readouts(cfg: Config, mech, parts):
    """``(x_emu, x_sim, n)``: the scoring block's readouts, both ways.

    The SAME patients through both, which is what makes the difference the
    surrogate's error rather than two clouds disagreeing. A row is kept only if
    every arm solved it, since the cloud has to be one population across
    scenarios.

    A precomposed readout takes its simulator side from the pool's own ``sp:``
    column, like a species. Taking the emulator's value on both sides -- which an
    earlier version did, believing the pool predated the column -- differences
    those rows to exactly zero, so the surrogate's worst column got the smallest
    allowance in ``V``.
    """
    import jax.numpy as jnp
    import pandas as pd

    meta = pool_stage.load_meta(cfg)
    n_design = int(meta["n_design"])
    component = np.asarray(meta["component"], dtype=int)
    param_names = list(meta["param_names"])
    species = list(parts["states"])

    frames, keep = {}, None
    for arm in train_stage.arm_names(cfg):
        df = pd.read_parquet(
            cfg.out / "reduced" / f"train_{arm}.parquet").set_index("sample_index")
        sp = [c for c in df.columns if c.startswith("sp:")]
        ok = (df["status"].to_numpy() == 0) & np.isfinite(
            df[sp].to_numpy(dtype=float)).all(axis=1)
        good = set(df.index[ok])
        keep = good if keep is None else (keep & good)
        frames[arm] = df

    # Held out (past the design) AND at the operating point (component 0); see
    # the module docstring for why both.
    idx = np.array(sorted(i for i in keep
                          if i >= n_design and component[i] == 0))
    if len(idx) < MIN_POOL:
        raise SystemExit(
            f"only {len(idx)} held-out patients at the operating point solved in "
            f"every arm, against a floor of {MIN_POOL}; E_B would be mostly its "
            f"own noise. The scoring block is {meta['n_score']} rows before "
            f"attrition, of which 1 in {meta['n_components']} sit at component 0. "
            f"Raise pool.n_score, or find out why the arms are losing them.")

    any_df = next(iter(frames.values()))
    log_theta = jnp.asarray(np.log(
        any_df.loc[idx, [f"param:{p}" for p in param_names]].to_numpy(float)))

    emu, sim = [], []
    for s, (arm, t) in enumerate(parts["scenarios"]):
        want = [f"sp:{n}@{t:g}"
                for n in (*species, *parts["extra"].get(s, ()))]
        absent = [c for c in want if c not in frames[arm].columns]
        if absent:
            raise SystemExit(
                f"the {arm} table lacks {absent[:3]}, so scenario {s} has no "
                f"simulator side; re-reduce it")
        sim.append(jnp.asarray(frames[arm].loc[idx, want].to_numpy(float)))
        # The same checkpoints the mechanism holds. Reloading from disk would be
        # a second copy able to differ from the one the fit runs.
        emu.append(mech.surrogate.species(log_theta, s))

    log_R_0 = _plug_in(parts["prior"], parts["log_R_0"])[2]
    h = mech.surrogate.readouts_of
    return h(tuple(emu), log_R_0), h(tuple(sim), log_R_0), len(idx)


def build(cfg: Config):
    """Rows, plans, ``V`` and ``T-hat``. Returns ``(Problem, parts)``."""
    from vpop.model.blocks import (assemble_V, block_draw_plan, emulator_E,
                                   restrict_plans, statistic_diffs,
                                   study_effect)
    from vpop.model.fit import Problem

    mech, parts = mechanism_stage.build(cfg)
    corpus = parts["corpus"]
    specs_by_cohort = corpus.by_cohort()
    # The registry declares every cohort the corpus knows; a fit uses fewer.
    plans = restrict_plans(
        block_draw_plan(corpus.cohorts, corpus.row_cohorts), set(specs_by_cohort))
    mu_0, omega_0, log_R_0 = _plug_in(parts["prior"], parts["log_R_0"])

    # The pivots, V^boot and T-hat, in one call. Two independent clouds for c_r
    # and V, the readout cloud inverted out of its channel before resampling, and
    # the designs and Beta masses -- all of it eq:V's own bookkeeping, none of it
    # this project's, so it is vpop's.
    #
    # screens=None leaves eq:elig on the surrogate's own gate for every cohort,
    # which is what this corpus says: the status head screens theta before the
    # arms split, and no study here declares enrolment criteria of its own. The
    # argument matters because it reaches V and tau together -- V is the spread
    # of the residual tau is standardised by, so a screen on one and not the
    # other leaves them describing different populations with nothing to see.
    problem, v_boot, observed = Problem.assemble(
        mech, specs_by_cohort, plans, mu_0=mu_0, omega_0=omega_0,
        log_R_0=log_R_0, screens=None, n_cloud=N_CLOUD_V,
        n_boot=int(cfg.fit["n_boot"]), n_design=N_DESIGN, seed=BOOT_SEED)
    refs = problem.refs

    rng = np.random.default_rng(BOOT_SEED + 1)
    x_emu, x_sim, n_pool = _pool_readouts(cfg, mech, parts)
    diffs = statistic_diffs(x_emu, x_sim, plans, specs_by_cohort, refs, mech,
                            n_cloud=mech.population.n_cloud,
                            n_draw=int(cfg.fit["n_diff"]), rng=rng,
                            designs=problem.designs,
                            mass_table=problem.mass_table)
    E, E_means = emulator_E(plans, diffs,
                            {c: len(s) for c, s in specs_by_cohort.items()})

    # eq:studyeff, marginalised exactly, so what reaches the likelihood is a
    # rank-one block per study. Zeros at tau_eta = 0, which is it switched off.
    study_of = study_of_cohort({c for p in plans for c in p.cohort_ids})
    eta = study_effect(plans, specs_by_cohort, study_of,
                       float(cfg.prior["tau_eta"]))
    cov = assemble_V(plans, v_boot, E, eta=eta)

    # eq:elig at the plug-in, for the report only: Problem.assemble already used
    # it. The effective fraction is what says how many patients V was really
    # estimated from, which a gated corpus needs and an ungated one does not.
    import jax.numpy as jnp

    from vpop.model.predict import patient_cloud
    p_ok = np.asarray(mech.surrogate.p_ok(
        patient_cloud(jnp.asarray(mu_0), jnp.asarray(omega_0), mech)))

    return problem, {**parts, "cov": cov, "observed": observed,
                     "specs": corpus.rows,
                     "plans": plans, "refs": np.asarray(refs),
                     # The addends travel separately so stage 8 can re-assemble
                     # with truncation_V without paying bootstrap_V and
                     # statistic_diffs again. Re-ridging an assembled V is not
                     # the same operation.
                     "v_boot": v_boot, "E": E, "eta": eta, "E_means": E_means,
                     "n_pool": n_pool, "p_ok": p_ok, "study_of": study_of}


def run(cfg: Config) -> Path:
    """Build the fixed side and freeze it. Returns the artifact directory."""
    from vpop.checks import width_shortfall
    from vpop.model.blocks import dbar_absorption, save_block_parts

    problem, parts = build(cfg)
    out = stage_dir(cfg, "problem")
    plans, v_boot, E = parts["plans"], parts["v_boot"], parts["E"]

    save_block_parts(out / "problem.npz", v_boot=v_boot, E=E,
                     E_mean=parts["E_means"], eta=parts["eta"],
                     observed=parts["observed"], refs=parts["refs"])
    (out / "rows.csv").write_text(
        "block,cohort_id,target_id,stat,p,n,scale,value\n" + "".join(
            f"{'+'.join(p.cohort_ids)},{s.cohort_id},{s.target_id},"
            f"{s.stat.value},{'' if s.p is None else s.p},{s.n},{s.scale},"
            f"{s.value!r}\n"
            for p in plans for c in p.cohort_ids
            for s in problem.specs_by_cohort[c]))

    # The ratio the whole surrogate question turns on: its own error against the
    # sampling noise it is added to, per row.
    ratio = np.concatenate([
        np.sqrt(np.diag(np.asarray(e)))
        / np.maximum(np.sqrt(np.diag(np.asarray(v))), 1e-300)
        for e, v in zip(E, v_boot)])
    # The surrogate's BIAS on the same scale, which is a different error from its
    # scatter: a bias shifts where a row is predicted and the fit absorbs it into
    # mu, where a covariance only widens the row. Nothing subtracts it today, so
    # this is the number that says whether anything should.
    sd_v = np.concatenate([np.sqrt(np.diag(np.asarray(v))) for v in v_boot])
    bias = np.concatenate([np.asarray(m) for m in parts["E_means"]])
    bias_ratio = np.abs(bias) / np.maximum(sd_v, 1e-300)
    # ...and against the bias's OWN standard error, since it is a mean over
    # n_diff clouds: below about 2 it is indistinguishable from zero.
    n_diff = int(cfg.fit["n_diff"])
    se = np.concatenate([np.sqrt(np.diag(np.asarray(e)) / max(n_diff, 1))
                         for e in E])
    bias_z = np.abs(bias) / np.maximum(se, 1e-300)
    # eq:absorbfrac. Nothing subtracts the offset because eq:disc's `a` acts
    # directly on these rows and pays for whatever it can represent; this is how
    # much that is. Near 0 the offset lands on mu instead.
    # eq:ratio, the draft's first check: can the model produce the spread the
    # sources report? The prior predictive residual on the rows that carry
    # width, at phi_0, so it needs no fit. `s` and `b_1` enter a scale row
    # additively, so the widening available to the model is the prior sd of
    # their sum.
    budget = float(np.hypot(float(cfg.prior["tau_s"]), float(cfg.prior["sigma_b"])))
    width = width_shortfall(parts["observed"], fit_spec(cfg, parts), problem,
                            parts["cov"].V, budget=budget)

    mech = problem.mech
    captured = dbar_absorption(
        parts["E_means"], parts["cov"].chol, problem.plans,
        problem.specs_by_cohort, mech.measurement.Z_a, mech.measurement.Z_b,
        {r: i for i, r in enumerate(mech.surrogate.readouts)})
    k = sum(len(o) for o in parts["observed"])

    write_meta(cfg, "problem", {
        # V itself, which is what every stage after this one consumes.
        "fingerprint": sha256_array(np.concatenate(
            [np.asarray(v).ravel() for v in parts["cov"].V])),
        "reads": {"stage:mechanism": read_meta(cfg, "mechanism")["fingerprint"],
                  "stage:pool": read_meta(cfg, "pool")["fingerprint"],
                  "stage:train": read_meta(cfg, "train")["fingerprint"],
                  "config:fit": sha256_config(cfg, "fit",
                                              ("n_boot", "n_diff")),
                  # tau_eta, eq:studyeff
                  "config:prior": sha256_config(cfg, "prior")},
        "n_rows": k, "n_blocks": len(plans),
        "blocks": [{"cohorts": list(p.cohort_ids),
                    "rows": len(o),
                    "exact": p.is_exact,
                    "unhonoured": list(p.unhonoured)}
                   for p, o in zip(plans, parts["observed"])],
        "n_cloud_v": N_CLOUD_V, "n_boot": int(cfg.fit["n_boot"]),
        "n_diff": int(cfg.fit["n_diff"]), "boot_seed": BOOT_SEED,
        "E_B": {"n_pool": parts["n_pool"],
                "ratio_median": float(np.median(ratio)),
                "ratio_p90": float(np.percentile(ratio, 90)),
                "ratio_max": float(ratio.max()),
                "V_inflation_median": float(np.median(np.sqrt(1 + ratio ** 2)))},
        "eligibility": {"mean": float(parts["p_ok"].mean()),
                        "effective_fraction":
                            float(parts["p_ok"].sum() ** 2
                                  / (len(parts["p_ok"])
                                     * (parts["p_ok"] ** 2).sum()))},
        "tau_eta": float(cfg.prior["tau_eta"]),
        "n_studies": len(set(parts["study_of"].values())),
        "unhonoured_overlaps": list(parts["cov"].unhonoured),
        "emulator_offset_absorbed": captured,
        "width_rows": width["n_width_rows"],
        "width_mean_shortfall": width["mean_shortfall"],
        "width_in_prior_sd": width["in_prior_sd"],
    })

    print(f"problem        {k} rows over {len(plans)} covariance blocks")
    for p, o in zip(plans, parts["observed"]):
        mark = "" if p.is_exact else f"  uncounted overlap {list(p.unhonoured)}"
        print(f"  {'+'.join(p.cohort_ids)[:52]:<52} {len(o):3d} rows{mark}")
    print(f"  E_B          from {parts['n_pool']} held-out patients at the "
          f"operating point, {cfg.fit['n_diff']} clouds")
    if width["n_width_rows"]:
        print(f"  eq:ratio     {width['n_width_rows']} width rows, mean "
              f"shortfall {width['mean_shortfall']:+.3f} log units = "
              f"{width['in_prior_sd']:.2f} prior sd of the available widening"
              f"{'  ABOVE 2' if width['in_prior_sd'] > 2 else ''}")
        worst = int(np.argmax(np.abs(width["z"])))
        print(f"               worst {width['labels'][worst]} "
              f"{width['shortfall'][worst]:+.3f} (z {width['z'][worst]:+.2f})")
    print(f"  eq:absorb    {captured:.3f} of the offset is in col(a, b); "
          f"{np.sqrt(max(1 - captured ** 2, 0)):.3f} lands on mu")
    print(f"  |bias|/sd_V  median {np.median(bias_ratio):.3f}, "
          f"p90 {np.percentile(bias_ratio, 90):.3f}, "
          f"max {bias_ratio.max():.3f}; |bias|/SE median "
          f"{np.median(bias_z):.1f}, max {bias_z.max():.1f}")
    print(f"  sqrt(E/V)    median {np.median(ratio):.2f}, p90 "
          f"{np.percentile(ratio, 90):.2f}, max {ratio.max():.2f}; V inflated "
          f"by a median {np.median(np.sqrt(1 + ratio ** 2)):.2f}x")
    print(f"  -> {out}")
    return out


def load(cfg: Config):
    """The frozen problem. Returns ``(Problem, BlockCovariance, observed, parts)``.

    ``V`` is read back rather than rebuilt -- it is the ten-minute part of this
    stage -- while the mechanism, the rows and the designs are rebuilt, being
    deterministic functions of the artifacts before it.
    """
    from vpop.model.blocks import assemble_V, read_block_parts

    read_meta(cfg, "problem")
    z = read_block_parts(cfg.out / "problem" / "problem.npz")
    problem, parts = build_light(cfg, z["refs"])
    v_boot, E, eta, observed = z["v_boot"], z["E"], z["eta"], z["observed"]
    if len(v_boot) != len(problem.plans):
        raise SystemExit(
            f"problem.npz holds {len(v_boot)} blocks and the rebuilt corpus "
            f"has {len(problem.plans)}. The corpus moved under the artifact; "
            f"rerun `problem --force`.")
    parts.update(v_boot=v_boot, E=E, eta=eta, refs=z["refs"])
    return (problem, assemble_V(problem.plans, v_boot, E, eta=eta), observed,
            parts)


def build_light(cfg: Config, refs):
    """The Problem without ``V``: the mechanism, the rows, the plans, the designs.

    Everything that is a deterministic function of the earlier artifacts and is
    cheap enough to redo. Split from :func:`build` so :func:`load` can pair it
    with a stored ``V`` instead of re-bootstrapping one.
    """
    import jax.numpy as jnp

    from vpop.model.blocks import block_draw_plan, restrict_plans
    from vpop.model.fit import Problem
    from vpop.model.predict import quantile_mass_table
    from vpop.model.rows import bootstrap_designs

    mech, parts = mechanism_stage.build(cfg)
    corpus = parts["corpus"]
    specs, by_cohort = corpus.rows, corpus.by_cohort()
    plans = restrict_plans(
        block_draw_plan(corpus.cohorts, corpus.row_cohorts), set(by_cohort))
    # The same seed and n_design Problem.assemble used, so the designs are the
    # ones V was frozen against. A different seed here would redraw them and
    # quietly unfreeze eq:V between the stage that built V and the stage that
    # reads it.
    problem = Problem(
        mech=mech, plans=plans, specs_by_cohort=by_cohort,
        refs=jnp.asarray(refs),
        designs=bootstrap_designs(specs, BOOT_SEED, n_boot=N_DESIGN),
        mass_table=quantile_mass_table(by_cohort, mech.population.n_cloud))
    return problem, {**parts, "specs": specs, "plans": plans}
