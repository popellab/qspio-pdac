"""Fit data the model generated itself, and see whether phi* comes back.

Four chains disagreeing on the real corpus has two explanations that no amount
of sampler work separates: the corpus does not determine phi, or the fit is
broken. Data drawn from the model at a known phi* separates them. If the chains
disagree here too, the flat directions are intrinsic and no metric, sampler or
run length will close them.

``--truth prior`` draws phi* from eq:pop, which is the honest identifiability
test. ``--truth consensus`` puts phi* at the mean of the three real chains that
agreed, which asks the same question about the geometry the real fit actually
sits in. They can answer differently and both are worth having.

One chain per task, npz per chain in vpop_fit's layout, so the same readers work.
"""
import argparse
import glob
from pathlib import Path

import numpy as np

import probe


def _truth_and_data(p, which, seed, consensus_dir=None):
    """``(truth dict, observed list)`` in ``problem.plans`` order."""
    import jax
    import jax.numpy as jnp
    from numpyro.infer import Predictive

    from qsp_inference.vpop.fit import population_model, site_spec

    # observed=None, or the T_ sites are conditioned on the real corpus and
    # nothing is generated.
    args = (p.prior, p.problem, p.cov.chol, None)
    names = [n for n, _, _ in site_spec(p.prior)]
    pred = Predictive(population_model, num_samples=1)
    draw = pred(jax.random.PRNGKey(seed), *args)
    draw = {k: np.asarray(v)[0] for k, v in draw.items()}

    if which in ("consensus", "draw"):
        if consensus_dir is None:
            raise SystemExit("--truth %s needs --consensus-dir" % which)
        cs = [np.load(q, allow_pickle=True)
              for q in sorted(glob.glob(str(Path(consensus_dir) / "chain_*.npz")))]
        keep = [0, 1, 2]
        if which == "consensus":
            # The mean of the agreeing chains, not of all of them: the point of
            # this arm is the geometry those three sit in.
            for n in names:
                draw[n] = np.mean([np.asarray(cs[i][n], float).mean(axis=0)
                                   for i in keep], axis=0)
        else:
            # A single draw, not the mean. The mean of a curved posterior can
            # sit where no draw does, which would make the consensus arm hard
            # for a reason that has nothing to do with the real geometry.
            i = int(np.random.default_rng(seed).integers(
                np.asarray(cs[0][names[0]]).shape[0]))
            print("  phi* is draw %d of chain 0" % i)
            for n in names:
                draw[n] = np.asarray(cs[0][n], float)[i]
        # Re-generate the rows at that phi*, since the prior-predictive rows
        # above belong to the prior draw.
        cond = {n: jnp.asarray(draw[n]) for n in names}
        import numpyro
        model = numpyro.handlers.condition(population_model, cond)
        with numpyro.handlers.seed(rng_seed=seed):
            tr = numpyro.handlers.trace(model).get_trace(*args)
        for k, v in tr.items():
            if k.startswith("T_") or k in ("mu", "omega"):
                draw[k] = np.asarray(v["value"])

    observed = [jnp.asarray(draw["T_" + p.problem.block_name(pl)])
                for pl in p.problem.plans]
    truth = {n: np.asarray(draw[n], float) for n in names}
    for d in ("mu", "omega"):
        if d in draw:
            truth[d] = np.asarray(draw[d], float)
    return truth, observed


def run(p, which, seed, chain_seed, warmup, samples, maxdepth, map_steps,
        consensus_dir, out):
    import jax
    import jax.numpy as jnp
    import numpyro
    from numpyro.infer import MCMC, NUTS

    from qsp_inference.vpop.fit import population_model, site_spec
    from qsp_inference.vpop.reports import laplace_inverse_mass, map_estimate

    truth, observed = _truth_and_data(p, which, seed, consensus_dir)
    args = (p.prior, p.problem, p.cov.chol, observed)
    print("phi* from %s, seed %d" % (which, seed))
    for n, v, _ in site_spec(p.prior):
        t = truth[n]
        print("  %-10s %s  |t| med %.3f max %.3f"
              % (n, np.shape(t), np.median(np.abs(t)), np.abs(t).max()))

    at, f_map = map_estimate(population_model, args, steps=map_steps,
                             lr=0.05, lr_final=1e-4)
    print("  MAP on the synthetic data: -log p = %.2f" % f_map)
    inv_mass = laplace_inverse_mass(p.prior, p.problem, p.cov.chol, at=at)

    init = {n: jnp.asarray(v) for n, v, _ in site_spec(p.prior)}
    kernel = NUTS(population_model, max_tree_depth=maxdepth, dense_mass=True,
                  inverse_mass_matrix=inv_mass, adapt_mass_matrix=False,
                  init_strategy=numpyro.infer.init_to_value(values=init))
    mcmc = MCMC(kernel, num_warmup=warmup, num_samples=samples, num_chains=1,
                progress_bar=False)
    mcmc.run(jax.random.PRNGKey(chain_seed), *args)
    mcmc.print_summary(exclude_deterministic=True)
    draws = {k: np.asarray(v) for k, v in mcmc.get_samples().items()}

    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    np.savez(out / ("chain_%d.npz" % chain_seed),
             **draws, **{"truth_" + k: v for k, v in truth.items()},
             prior_tau_u=float(p.prior.tau_u))
    print("wrote %s" % (out / ("chain_%d.npz" % chain_seed)))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--truth", default="prior",
                    choices=("prior", "consensus", "draw"))
    ap.add_argument("--seed", type=int, default=0, help="the phi* draw")
    ap.add_argument("--chain-seed", type=int, default=0)
    ap.add_argument("--warmup", type=int, default=1000)
    ap.add_argument("--samples", type=int, default=2000)
    ap.add_argument("--maxdepth", type=int, default=8)
    ap.add_argument("--map-steps", type=int, default=4000)
    ap.add_argument("--consensus-dir", default=None)
    ap.add_argument("--mu-basis", type=Path, default=None)
    ap.add_argument("--fix-omega", nargs="*", default=())
    ap.add_argument("--n-cloud", type=int, default=250)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    kw = dict(pinned=False, fix_s=True, mu_basis=a.mu_basis,
              fix_omega=tuple(a.fix_omega))
    out = probe.VPOP / a.out
    # probe.smoke would run the FULL warmup and sampling at the small cloud,
    # which is the expensive half of this script rather than the cheap one. Same
    # idea, own budget: every line executes, at five draws.
    print("######## smoke, n_cloud=%d" % probe.SMOKE_CLOUD)
    try:
        run(probe.load(n_cloud=probe.SMOKE_CLOUD, **kw), a.truth, a.seed,
            a.chain_seed, 5, 5, a.maxdepth, 20, a.consensus_dir, out / "smoke")
    except Exception as exc:
        raise SystemExit("smoke pass failed at n_cloud=%d: %s: %s"
                         % (probe.SMOKE_CLOUD, type(exc).__name__, exc))
    print("\n######## real, n_cloud=%d" % a.n_cloud)
    run(probe.load(n_cloud=a.n_cloud, **kw), a.truth, a.seed, a.chain_seed,
        a.warmup, a.samples, a.maxdepth, a.map_steps, a.consensus_dir, out)
