"""tau for many draws at once, and prior draws without re-tracing the model.

Both checks that read the posterior -- ppc.py and loo.py -- were paying twice.
tau ran one draw per call, so the emulator saw 250 patients at a time instead of
a batch, and the prior draws called initialize_model per sample, which traces
the whole numpyro model to produce one draw.

    from taubatch import tau_draws, prior_draws
"""
from __future__ import annotations

import numpy as np


def tau_draws(p, site_dicts, chunk=25, verify=3):
    """``(S, R)`` tau, vmapped over draws in chunks of ``chunk``.

    ``verify`` draws are also computed one at a time and compared, because a
    vmap that batches the wrong axis returns the right shape full of the wrong
    numbers, which is the failure this codebase keeps warning about.
    """
    import jax
    import jax.numpy as jnp

    from qsp_inference.vpop.fit import phi_from_sites
    from qsp_inference.vpop.predict import tau_all

    q = p.problem
    keys = sorted(site_dicts[0])

    def one(sites):
        mu, omega, a, b, beta_free, log_R = phi_from_sites(sites, p.prior)
        return jnp.concatenate(tau_all(
            mu, omega, a, b, beta_free, q.plans, q.specs_by_cohort, q.refs,
            q.mech, log_R=log_R, designs=q.designs, mass_table=q.mass_table))

    stacked = {k: jnp.asarray(np.stack([d[k] for d in site_dicts]))
               for k in keys}
    n = len(site_dicts)

    try:
        batched = jax.jit(jax.vmap(one))
        out = []
        for i in range(0, n, chunk):
            sl = {k: v[i:i + chunk] for k, v in stacked.items()}
            out.append(np.asarray(batched(sl), dtype=float))
            print("    %d/%d draws" % (min(i + chunk, n), n), flush=True)
        taus = np.concatenate(out, axis=0)
    except Exception as exc:
        print("    vmap path failed (%s: %s), falling back to one draw at a "
              "time -- same numbers, slower" % (type(exc).__name__, exc))
        taus = np.stack([np.asarray(one({k: jnp.asarray(d[k]) for k in keys}),
                                    dtype=float) for d in site_dicts])
        return taus

    m = min(verify, n)
    if m:
        ref = np.stack([np.asarray(one({k: jnp.asarray(site_dicts[i][k])
                                        for k in keys}), dtype=float)
                        for i in range(m)])
        d = float(np.max(np.abs(ref - taus[:m])))
        print("    vmap checked against %d single draws, max |diff| %.2e" % (m, d))
        if d > 1e-8:
            raise SystemExit(
                "batched tau disagrees with the single-draw path by %.3g. One "
                "of them is wrong and both would be quoted as tau." % d)
    return taus


def prior_draws(p, n, seed=10_000, return_sites=None):
    """``n`` draws from eq:pop's prior, traced once.

    numpyro's Predictive vectorises over samples, so the model is traced once
    rather than once per draw. ``observed=None`` is what fit.py's
    population_model already documents as the prior-predictive path.
    """
    import jax

    from numpyro.infer import Predictive

    from qsp_inference.vpop.fit import population_model, site_spec

    names = [nm for nm, _, _ in site_spec(p.prior)]
    sites = list(return_sites or names)
    pred = Predictive(population_model, num_samples=n, return_sites=sites)
    d = pred(jax.random.PRNGKey(seed), p.prior, p.problem, p.cov.chol, None)
    d = {k: np.asarray(v, dtype=float) for k, v in d.items() if k in names}
    return [{k: v[i] for k, v in d.items()} for i in range(n)]
