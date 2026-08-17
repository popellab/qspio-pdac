"""The same posterior under WALNUTS, and under nutpie's NUTS for contrast.

Two different claims about why the k=16 arm will not mix, and they want
different tools.

nutpie's claim is the mass matrix: numpyro adapts a DENSE one from a window
smaller than the dimension, 500 draws for 304 coordinates, and in the map_on arm
that produced a metric worse than the Gauss-Newton it replaced (omega n_eff 1361
-> 178, every chain pinned at the depth cap). ``low_rank`` is built for
d >> draws.

WALNUTS' claim is the step size, and it fits what the chains actually show:
the step size collapses about 3.5x in places while trajectories saturate the
depth cap, so one GLOBAL step size is being asked to serve both the tight and
the wide parts of a ridge. WALNUTS refines the step within a single orbit
(``max_step_halvings``) where the Hamiltonian error demands it, and leaves the
rest of the orbit coarse. On Neal's funnel it recovers the known marginal that
both nutpie adaptations miss.

Chains are written one npz per chain in vpop_fit's layout, so the same reader
compares these against the numpyro arms.
"""
import argparse
from pathlib import Path

import numpy as np

import probe


def _flat_model(p):
    """``(ndim, logp_and_grad, expand, unravel)`` on the unconstrained vector."""
    import jax
    import jax.numpy as jnp
    from jax.flatten_util import ravel_pytree

    from qsp_inference.vpop.fit import population_model, site_spec
    from qsp_inference.vpop.reports import (constrain_fn, potential_fn,
                                            unconstrain)

    args = (p.prior, p.problem, p.cov.chol, p.observed)
    z0 = unconstrain(population_model, args,
                     {n: v for n, v, _ in site_spec(p.prior)})
    flat0, unravel = ravel_pytree(z0)

    # Both samplers want a LOG DENSITY and its gradient. potential_fn is
    # -log p, so the sign flips here and nowhere else.
    pot = potential_fn(population_model, args)
    vg = jax.jit(jax.value_and_grad(lambda w: -pot(unravel(w))))
    post = constrain_fn(population_model, args)
    expand = jax.jit(jax.vmap(lambda w: post(unravel(w))))
    return int(flat0.size), vg, expand, unravel, flat0


def _init_inv_metric(p, ndim, mass_at="map", map_steps=4000):
    """The Laplace ``G^-1``'s diagonal, in ``ravel_pytree`` order.

    walnutpie's metric is diagonal, so this is the dense block the numpyro arms
    pass to ``inverse_mass_matrix`` with its off-diagonal dropped. Both orders
    are the sorted site names, which is why the two line up.

    ``at`` is a point, not a name: ``mass_at="map"`` optimises for one.
    """
    from qsp_inference.vpop.fit import population_model
    from qsp_inference.vpop.reports import laplace_inverse_mass, map_estimate

    args = (p.prior, p.problem, p.cov.chol, p.observed)
    at = None
    if mass_at == "map":
        at, f_map = map_estimate(population_model, args, steps=map_steps,
                                 lr=0.05, lr_final=1e-4)
        print("  metric point: MAP, -log p = %.1f" % f_map)
    blocks = laplace_inverse_mass(p.prior, p.problem, p.cov.chol, at=at)
    (block,) = blocks.values()
    d = np.diag(np.asarray(block, dtype=float)).copy()
    if d.size != ndim:
        raise SystemExit("metric is %d wide against %d coordinates"
                         % (d.size, ndim))
    if not (np.isfinite(d).all() and (d > 0).all()):
        raise SystemExit("Laplace metric has a non-positive diagonal entry")
    print("  metric diag: min %.3g median %.3g max %.3g"
          % (d.min(), np.median(d), d.max()))
    return d


def _summarise(by_chain, expand, out=None, p=None):
    """``by_chain`` is a list of (draws, ndim) unconstrained arrays."""
    import jax.numpy as jnp
    from numpyro.diagnostics import effective_sample_size, split_gelman_rubin

    con = [ {k: np.asarray(v, float) for k, v in
             expand(jnp.asarray(c, dtype=jnp.float64)).items()}
            for c in by_chain ]
    # walnuts' controller stops each chain on its own, so the four come back
    # ragged and R-hat has nothing rectangular to read. Truncate to the shortest
    # rather than pad: a short chain is short because the controller was
    # satisfied, and dropping its tail loses draws while inventing none. Said out
    # loud, since a silent truncation reads as though every draw was used.
    lens = [len(c[next(iter(c))]) for c in con]
    keep = min(lens)
    if len(set(lens)) > 1:
        print("\n  chains stopped at %s draws; R-hat and n_eff read the first %d "
              "of each, dropping %d in total"
              % (lens, keep, sum(lens) - keep * len(lens)))
        con = [{k: v[:keep] for k, v in c.items()} for c in con]

    print("\n%-8s %5s  %-22s %9s %9s"
          % ("site", "n", "pass 1.01/1.05/1.10/1.30", "neff med", "neff min"))
    for site in ("mu_c", "mu", "omega"):
        if site not in con[0]:
            continue
        x = np.stack([c[site] for c in con])
        x = x.reshape(x.shape[0], x.shape[1], -1)
        rh = np.asarray(split_gelman_rubin(x), float).ravel()
        ne = np.asarray(effective_sample_size(x), float).ravel()
        print("%-8s %5d  %-22s %9.0f %9.1f"
              % (site, len(rh),
                 " ".join("%d" % int((rh <= t).sum())
                          for t in (1.01, 1.05, 1.10, 1.30)),
                 np.median(ne), ne.min()))
    if out is not None:
        out = Path(out)
        out.mkdir(parents=True, exist_ok=True)
        # The same metadata vpop_fit writes beside its sites. Without it a chain
        # here carries no parameter names, and every reader that reports a
        # coordinate by name -- worst_coords above all -- cannot read these at
        # all. Cheaper to write it once than to special-case each reader.
        meta = {}
        if p is not None:
            meta["param_names"] = np.array(
                [str(x) for x in p.parts["param_names"]], dtype=object)
            for key, val in (("prior_mu_0", getattr(p.prior, "mu_0", None)),
                             ("prior_omega_0", getattr(p.prior, "omega_0", None)),
                             ("prior_log_R_0", getattr(p.prior, "log_R_0", None))):
                if val is not None:
                    meta[key] = np.asarray(val, dtype=float)
            # Whether eq:elig was ON. Nothing else in the file records it, and a
            # reader cannot recover it from the sites: a gated and an ungated fit
            # have identical latent spaces. vpop_emit's caveat is about exactly
            # this and had it hard-coded, so an emitted VPop could claim the
            # opposite of what the fit did.
            meta["used_eligibility"] = np.asarray(p.mech.w_fn is not None)
        for i, c in enumerate(con):
            np.savez(out / ("chain_%d.npz" % i), **c, **meta)
        print("\nwrote %d chains to %s%s" % (len(con), out,
              "" if meta else "  (no metadata: readers keyed on names will not open these)"))


def run(p, sampler, draws, tune, chains, cores, adaptation, seed, maxdepth,
        cutoff, gamma, metric="map", jitter=0.05, refresh=50, map_steps=4000,
        out=None, early_stop=True):
    import jax.numpy as jnp
    ndim, vg, expand, _unravel, flat0 = _flat_model(p)
    print("%d unconstrained coordinates, sampler=%s" % (ndim, sampler))

    def logp_np(x):
        v, g = vg(jnp.asarray(x, dtype=jnp.float64))
        v = float(v)
        g = np.asarray(g, dtype="float64", order="C")
        # Both samplers estimate their mass online from the draws, so a single
        # non-finite value poisons the estimate rather than being rejected.
        # Reject here instead, which is what the numpyro arms' NaN guard does.
        if not np.isfinite(v) or not np.isfinite(g).all():
            return -1e300, np.zeros(ndim, dtype="float64")
        return v, g

    if sampler == "walnuts":
        import walnutpie as wp
        # Its own default draws inits uniform in a radius-2 ball, which at this
        # dimension lands where the emulator is extrapolating and the online
        # mass estimate goes non-finite ("inv_mass must be in (0, inf)"). Start
        # from the model's own point, as --init median does.
        rng = np.random.default_rng(seed)
        inits = (np.asarray(flat0, dtype="float64")[None]
                 + jitter * rng.standard_normal((chains, ndim)))
        print("tune<=%d draws<=%d chains=%d  init=median+%.2g  metric=%s"
              % (tune, draws, chains, jitter, metric))
        inv = (None if metric == "unit"
               else _init_inv_metric(p, ndim, metric, map_steps))
        # refresh defaults to 0, which is silent. A run this long with no output
        # is indistinguishable from a hung one.
        # Its minima default to 50 and are checked against the maxima, so a
        # smoke budget under 50 is rejected rather than clamped.
        #
        # The controller stops a chain anywhere between the minimum and the
        # maximum on an R-hat of its own. On the 122-row fit it stopped four
        # chains at 54 to 110 draws reporting 1.01, while split-Gelman-Rubin over
        # the sites had 8 of 16 mu_c coordinates outside 1.30. Setting the minima
        # to the maxima leaves it nowhere to stop, which is the only way to ask
        # what the sampler does rather than what its controller believes.
        min_w = min(50, tune) if early_stop else tune
        min_s = min(50, draws) if early_stop else draws
        if not early_stop:
            print("  early stopping OFF: %d warmup and %d sampling forced"
                  % (min_w, min_s))
        outs = wp.walnuts_pyfunc(logp_np, num_params=ndim, num_chains=chains,
                                 inits=inits, init_inv_metric=inv,
                                 seed=seed, max_warmup_iter=tune,
                                 max_sampling_iter=draws,
                                 min_warmup_iter=min_w,
                                 min_sampling_iter=min_s,
                                 max_trajectory_doublings=maxdepth,
                                 refresh=refresh)
        by_chain = [np.asarray(o, dtype=float) for o in outs]
        print("draws per chain: %s" % [c.shape[0] for c in by_chain])
    else:
        import nutpie
        print("adaptation=%s tune=%d draws=%d chains=%d cores=%d maxdepth=%d"
              % (adaptation, tune, draws, chains, cores, maxdepth))

        def make_logp_fn():
            def logp(x, **shared):
                return logp_np(x)
            return logp

        def make_expand_fn(s1, s2, c):
            def ex(x, **shared):
                return {"z": np.asarray(x, dtype="float64").reshape(ndim)}
            return ex

        model = nutpie.compiled_pyfunc.from_pyfunc(
            ndim=ndim, make_logp_fn=make_logp_fn, make_expand_fn=make_expand_fn,
            expanded_dtypes=[np.dtype("float64")], expanded_shapes=[(ndim,)],
            expanded_names=["z"])
        # nutpie renamed these into a single `adaptation` choice at 0.16.11,
        # which needs python 3.12; the cluster venv is 3.11 and gets 0.16.8,
        # where they are separate booleans. Same features, older spelling.
        import inspect
        have = inspect.signature(nutpie.sample).parameters
        if "adaptation" in have:
            kw = dict(adaptation=adaptation)
            if adaptation == "low_rank":
                kw.update(mass_matrix_eigval_cutoff=cutoff,
                          mass_matrix_gamma=gamma)
        else:
            kw = {}
            if adaptation == "low_rank":
                kw["low_rank_modified_mass_matrix"] = True
            elif adaptation == "flow":
                kw["transform_adapt"] = True
            elif adaptation == "draw_diag":
                raise SystemExit("draw_diag needs nutpie >= 0.16.11 (python 3.12)")
            print("  nutpie %s: using the pre-0.16.11 spelling %s"
                  % (nutpie.__version__, kw or "{} (diag)"))
        tr = nutpie.sample(model, draws=draws, tune=tune, chains=chains,
                           cores=cores, seed=seed,
                           maxdepth=maxdepth, progress_bar=False,
                           save_warmup=False, **kw)
        st = tr.sample_stats
        steps = np.asarray(st["n_steps"].values, float)
        print("%d divergences, %.0f leapfrog/draw, %.0f%% at the depth cap"
              % (int(np.asarray(st["diverging"].values).sum()), steps.mean(),
                 100.0 * (steps >= 2 ** maxdepth - 1).mean()))
        by_chain = [np.asarray(tr.posterior["z"].values[c], float)
                    for c in range(chains)]

    _summarise(by_chain, expand, out, p)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--sampler", default="walnuts",
                    choices=("walnuts", "nutpie"))
    ap.add_argument("--draws", type=int, default=1000)
    ap.add_argument("--tune", type=int, default=1000)
    ap.add_argument("--chains", type=int, default=4)
    ap.add_argument("--cores", type=int, default=4)
    ap.add_argument("--adaptation", default="low_rank",
                    choices=("diag", "draw_diag", "low_rank", "flow"),
                    help="nutpie only")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--maxdepth", type=int, default=8,
                    help="nutpie: max tree depth. walnuts: max doublings")
    ap.add_argument("--cutoff", type=float, default=100.0)
    ap.add_argument("--gamma", type=float, default=1e-5)
    ap.add_argument("--metric", default="map", choices=("map", "prior", "unit"),
                    help="walnuts only: where the initial diagonal inverse "
                         "metric is linearised, or unit for none")
    ap.add_argument("--jitter", type=float, default=0.05,
                    help="walnuts only: sd of the spread around the init point")
    ap.add_argument("--refresh", type=int, default=50,
                    help="walnuts only: iterations between progress lines")
    ap.add_argument("--map-steps", type=int, default=4000)
    ap.add_argument("--out", default=None)
    ap.add_argument("--pinned", action="store_true")
    # eq:abprior's widths, so the discrepancy can be RESTRICTED and not only kept
    # or removed. --pinned drops the sites entirely; these leave them in and
    # narrow them, which is the arm that separates "the corpus needs eq:disc"
    # from "eq:disc absorbs more than the corpus can say". Applied to the built
    # prior rather than to the rubric, so one arm cannot move the default under
    # every other run reading the same vpop_config.yaml.
    ap.add_argument("--sigma-a", type=float, default=None)
    ap.add_argument("--sigma-b", type=float, default=None)
    # The numpyro arms this is compared against all run --fix-s with a k=16 mu
    # basis and initial_tumour_diameter's omega fixed. Without these the model
    # is a different one and the n_eff columns are not comparable.
    ap.add_argument("--fix-s", action="store_true")
    ap.add_argument("--mu-basis", type=Path, default=None)
    ap.add_argument("--fix-omega", nargs="*", default=())
    # eq:elig, so the gated posterior the numpyro arms collapse on can be put
    # under this sampler too. n_cloud stays out of kw: the smoke pass sets its
    # own and passing both would collide.
    ap.add_argument("--n-cloud", type=int, default=250)
    ap.add_argument("--eligibility", action="store_true")
    ap.add_argument("--gate", type=Path, default=None)
    ap.add_argument("--no-early-stop", action="store_true",
                    help="walnuts only: force the full tune and draws instead of "
                         "letting its controller stop a chain early")
    a = ap.parse_args()
    if a.pinned and (a.sigma_a is not None or a.sigma_b is not None):
        raise SystemExit(
            "--pinned already holds a and b at zero, so --sigma-a/--sigma-b "
            "would set the width of a site that is not sampled. Pass one or "
            "the other.")
    kw = dict(pinned=a.pinned, fix_s=a.fix_s, mu_basis=a.mu_basis,
              fix_omega=tuple(a.fix_omega), eligibility=a.eligibility,
              gate=a.gate)

    def _load(n_cloud):
        """A built probe with eq:abprior narrowed, if this arm narrows it.

        replace() re-runs __post_init__, so a width that breaks an invariant is
        caught here rather than at the first gradient.
        """
        pr = probe.load(n_cloud=n_cloud, **kw)
        if a.sigma_a is None and a.sigma_b is None:
            return pr
        import dataclasses
        pr.prior = dataclasses.replace(
            pr.prior,
            sigma_a=pr.prior.sigma_a if a.sigma_a is None else a.sigma_a,
            sigma_b=pr.prior.sigma_b if a.sigma_b is None else a.sigma_b)
        print("  eq:abprior narrowed: sigma_a %.3g, sigma_b %.3g"
              % (pr.prior.sigma_a, pr.prior.sigma_b))
        return pr

    out = None if a.out is None else (probe.VPOP / a.out)
    # probe.smoke would rerun the sampling verbatim at the small cloud, and the
    # sampling IS the expensive half here. Same coverage, own budget.
    print("######## smoke, n_cloud=%d" % probe.SMOKE_CLOUD)
    try:
        run(_load(probe.SMOKE_CLOUD), a.sampler, 20, 20,
            a.chains, a.cores, a.adaptation, a.seed, a.maxdepth, a.cutoff,
            a.gamma, a.metric, a.jitter, 10, 20, None)
    except Exception as exc:
        raise SystemExit("smoke pass failed at n_cloud=%d: %s: %s"
                         % (probe.SMOKE_CLOUD, type(exc).__name__, exc))
    print("\n######## real")
    run(_load(a.n_cloud), a.sampler, a.draws, a.tune, a.chains, a.cores,
        a.adaptation, a.seed, a.maxdepth, a.cutoff, a.gamma, a.metric,
        a.jitter, a.refresh, a.map_steps, out, early_stop=not a.no_early_stop)
