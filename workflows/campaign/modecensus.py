"""How many optima, and are they the basins the chains found?

multistart.py asked the count. This asks the count AND the identity, because the
count alone was not readable: three MCMC basins are already known and they differ
in where they put cd8gzmb, so an optimum can be matched against them instead of
being a bare -log p. Each optimum is labelled by tau on a named set of rows.

Its two inherited lessons, from the run whose spread turned out to measure
progress rather than optima: starts are genuine prior draws through numpyro's own
init, and every point carries the gradient norm it stopped at. A point with a
live gradient is a waypoint, not a mode.

    python modecensus.py --starts 4 --seed 100 --out census_00.npz
    python modecensus.py --merge census_*.npz
"""
from __future__ import annotations

import argparse
import fnmatch
import glob

import numpy as np

import probe

# the rows the three known basins disagree about, so an optimum can be placed
SIGNATURE = ("*cd8gzmb*", "*cd8exh_pct*", "*treg_fraction_baseline*")


def _sig_ix(p):
    keep = [i for i, lab in enumerate(p.labels)
            if any(fnmatch.fnmatch(str(lab), g) for g in SIGNATURE)]
    return keep, [str(p.labels[i]) for i in keep]


def run(p, n_start, steps, lr, lr_final, seed0, out):
    import jax
    import jax.numpy as jnp
    from numpyro.infer.initialization import init_to_sample
    from numpyro.infer.util import initialize_model

    from qsp_inference.vpop.fit import population_model, site_spec
    from qsp_inference.vpop.reports import constrain, map_estimate, potential_fn

    args = (p.prior, p.problem, p.cov.chol, p.observed)
    spec = site_spec(p.prior)
    names = [n for n, _, _ in spec]
    pot = potential_fn(population_model, args)
    grad = jax.jit(jax.grad(pot))
    keep, siglabels = _sig_ix(p)
    obs = np.concatenate([np.asarray(y, float) for y in p.observed])

    def gnorm(z):
        g = grad({k: jnp.asarray(v) for k, v in z.items()})
        return float(jnp.sqrt(sum(jnp.sum(jnp.asarray(v) ** 2)
                                  for v in g.values())))

    print("sites: %s" % ", ".join(names))
    print("%d starts, %d Adam steps, lr %g -> %g, seeds %d..%d\n"
          % (n_start, steps, lr, lr_final, seed0, seed0 + n_start - 1))

    fs, gs, sigs, zs = [], [], [], []
    for i in range(n_start):
        drawn = initialize_model(jax.random.PRNGKey(seed0 + i),
                                 population_model, model_args=args,
                                 init_strategy=init_to_sample)
        init = {k: v for k, v in
                constrain(population_model, args, drawn.param_info.z).items()
                if k in names}
        z, f = map_estimate(population_model, args, steps=steps, lr=lr,
                            lr_final=lr_final, init=init, unconstrained=True)
        con = constrain(population_model, args, z)
        from qsp_inference.vpop.fit import phi_from_sites
        phi = phi_from_sites({k: jnp.asarray(v) for k, v in con.items()},
                             p.prior)
        mu, omega, a, b, beta_free, log_R = phi
        t = np.asarray(p.tau(mu, omega, a=a, b=b, log_R=log_R), dtype=float)
        fs.append(f)
        gs.append(gnorm(z))
        sigs.append(t[keep] - obs[keep])
        zs.append({k: np.asarray(v, float) for k, v in z.items()})
        print("  seed %3d  -log p %12.2f   |grad| %10.3g" % (seed0 + i, f, gs[-1]))

    if out is not None:
        np.savez(out, neg_logp=np.array(fs), grad_norm=np.array(gs),
                 sig=np.array(sigs), sig_labels=np.array(siglabels),
                 seeds=np.arange(seed0, seed0 + n_start),
                 **{"opt%02d_%s" % (i, k): v
                    for i, d in enumerate(zs) for k, v in d.items()})
        print("\nwrote %s" % out)


def merge(paths):
    fs, gs, sig, seeds, labels = [], [], [], [], None
    for q in paths:
        d = np.load(q, allow_pickle=True)
        fs.append(d["neg_logp"]); gs.append(d["grad_norm"])
        sig.append(d["sig"]); seeds.append(d["seeds"])
        labels = [str(x) for x in d["sig_labels"]]
    fs = np.concatenate(fs); gs = np.concatenate(gs)
    sig = np.concatenate(sig); seeds = np.concatenate(seeds)
    print("%d starts over %d files" % (len(fs), len(paths)))

    settled = gs < 1.0
    print("%d settled (|grad| < 1), %d still descending"
          % (int(settled.sum()), int((~settled).sum())))
    if not settled.any():
        raise SystemExit("nothing settled; raise --steps before reading counts")

    best = fs[settled].min()
    order = np.argsort(np.where(settled, fs, np.inf))
    print("\n%6s %12s %10s %11s %9s" % ("seed", "-log p", "vs best", "|grad|", "ok"))
    for i in order:
        print("%6d %12.2f %10.2f %11.3g %9s"
              % (seeds[i], fs[i], fs[i] - best, gs[i],
                 "yes" if settled[i] else "NO"))

    # cluster on the signature, not on -log p: two optima can sit at the same
    # height and still be different explanations of the same rows
    ix = [i for i in order if settled[i]]
    groups = []
    for i in ix:
        for g in groups:
            if float(np.max(np.abs(sig[i] - sig[g[0]]))) < 0.5:
                g.append(i); break
        else:
            groups.append([i])
    print("\n%d distinct optima by signature (max|d tau| > 0.5 on %d rows)"
          % (len(groups), sig.shape[1]))
    for g in groups:
        print("\n  -log p %.2f (+%.2f), %d start(s): seeds %s"
              % (fs[g[0]], fs[g[0]] - best, len(g),
                 ",".join(str(seeds[x]) for x in sorted(g))))
        for k, lab in enumerate(labels):
            print("      %-46s tau-obs %+7.3f  = x%.3g"
                  % (lab[:46], sig[g[0]][k], float(np.exp(sig[g[0]][k]))))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--starts", type=int, default=4)
    ap.add_argument("--steps", type=int, default=4000)
    ap.add_argument("--lr", type=float, default=0.05)
    ap.add_argument("--lr-final", type=float, default=1e-4)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", default=None)
    ap.add_argument("--merge", nargs="*", default=None)
    ap.add_argument("--mu-basis", default=None)
    ap.add_argument("--n-cloud", type=int, default=250)
    a = ap.parse_args()
    if a.merge is not None:
        paths = [q for pat in a.merge for q in sorted(glob.glob(pat))]
        return merge(paths)
    out = None if a.out is None else (probe.VPOP / a.out)
    kw = dict(pinned=False, fix_s=True, fix_omega=("initial_tumour_diameter",),
              mu_basis=None if a.mu_basis is None else probe.VPOP / a.mu_basis)
    print("######## smoke, n_cloud=%d" % probe.SMOKE_CLOUD)
    try:
        run(probe.load(n_cloud=probe.SMOKE_CLOUD, **kw), 1, 20, a.lr,
            a.lr_final, a.seed, None)
    except Exception as exc:
        raise SystemExit("smoke pass failed at n_cloud=%d: %s: %s"
                         % (probe.SMOKE_CLOUD, type(exc).__name__, exc))
    print("\n######## real, n_cloud=%d" % a.n_cloud)
    run(probe.load(n_cloud=a.n_cloud, **kw), a.starts, a.steps, a.lr,
        a.lr_final, a.seed, out)


if __name__ == "__main__":
    main()
