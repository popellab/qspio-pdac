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


def _summarise(by_chain, expand, out=None):
    """``by_chain`` is a list of (draws, ndim) unconstrained arrays."""
    import jax.numpy as jnp
    from numpyro.diagnostics import effective_sample_size, split_gelman_rubin

    con = [ {k: np.asarray(v, float) for k, v in
             expand(jnp.asarray(c, dtype=jnp.float64)).items()}
            for c in by_chain ]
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
        for i, c in enumerate(con):
            np.savez(out / ("chain_%d.npz" % i), **c)
        print("\nwrote %d chains to %s" % (len(con), out))


def run(p, sampler, draws, tune, chains, cores, adaptation, seed, maxdepth,
        cutoff, gamma, out=None):
    import jax.numpy as jnp
    ndim, vg, expand, _unravel, _flat0 = _flat_model(p)
    print("%d unconstrained coordinates, sampler=%s" % (ndim, sampler))

    def logp_np(x):
        v, g = vg(jnp.asarray(x, dtype=jnp.float64))
        return float(v), np.asarray(g, dtype="float64", order="C")

    if sampler == "walnuts":
        import walnutpie as wp
        print("tune<=%d draws<=%d chains=%d  (online r-hat drives termination)"
              % (tune, draws, chains))
        outs = wp.walnuts_pyfunc(logp_np, num_params=ndim, num_chains=chains,
                                 seed=seed, max_warmup_iter=tune,
                                 max_sampling_iter=draws,
                                 max_trajectory_doublings=maxdepth)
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

    _summarise(by_chain, expand, out)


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
    ap.add_argument("--out", default=None)
    ap.add_argument("--pinned", action="store_true")
    a = ap.parse_args()
    probe.smoke(run, a.sampler, a.draws, a.tune, a.chains, a.cores,
                a.adaptation, a.seed, a.maxdepth, a.cutoff, a.gamma,
                None if a.out is None else (probe.VPOP / a.out),
                pinned=a.pinned)
