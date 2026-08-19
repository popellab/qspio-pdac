"""Every row's residual at a census optimum, worst first.

misfit.py reads chains. This reads the MAP points modecensus wrote, so the
worst-row table is available in the fast loop rather than after a fit.

    python mapmisfit.py --census 'c123_*.npz' --mu-basis basis_w_k16_123.npz
"""
from __future__ import annotations

import argparse
import glob

import numpy as np

import probe
from residuals import _groups, _z


def run(p, pattern, top):
    import jax.numpy as jnp

    from qsp_inference.vpop.fit import (phi_from_sites, population_model,
                                        site_spec)
    from qsp_inference.vpop.reports import constrain

    paths = sorted(glob.glob(pattern))
    fs, opts = [], []
    for q in paths:
        d = np.load(q, allow_pickle=True)
        n = len(d["neg_logp"])
        for i in range(n):
            keys = [k for k in d.files if k.startswith("opt%02d_" % i)]
            if not keys:
                continue
            fs.append(float(d["neg_logp"][i]))
            opts.append({k.split("_", 1)[1]: d[k] for k in keys})
    if not opts:
        raise SystemExit("no optima in %s" % pattern)
    j = int(np.argmin(fs))
    print("  %d optima, best -log p %.2f (of %d files)" % (len(fs), fs[j], len(paths)))

    args = (p.prior, p.problem, p.cov.chol, p.observed)
    names = [n for n, _, _ in site_spec(p.prior)]
    con = constrain(population_model, args,
                    {k: jnp.asarray(v) for k, v in opts[j].items() if k in names})
    phi = phi_from_sites({k: jnp.asarray(v) for k, v in con.items()}, p.prior)
    z = np.asarray(_z(p, phi, p.observed), dtype=float)

    tgt, coh, scale, zrow = _groups(p)
    print("  sum z2 %.1f over %d rows, max|z| %.2f, |z|>2 in %d"
          % (float((z ** 2).sum()), len(z), float(np.abs(z).max()),
             int((np.abs(z) > 2).sum())))

    obs = np.concatenate([np.asarray(y, float) for y in p.observed])
    from qsp_inference.vpop.predict import tau_all
    mu, omega, a, b, beta_free, log_R = phi
    q = p.problem
    tau = np.concatenate([np.asarray(x, float) for x in tau_all(
        mu, omega, a, b, beta_free, q.plans, q.specs_by_cohort, q.refs, q.mech,
        log_R=log_R, designs=q.designs, mass_table=q.mass_table)])

    print("\n  the %d worst rows" % top)
    print("  %-52s %6s %9s %9s %8s" % ("row", "stat", "obs", "tau", "z"))
    for i in np.argsort(-np.abs(z))[:top]:
        print("  %-52s %6s %9.4g %9.4g %+8.2f"
              % (str(p.labels[i])[:52], str(p.stat[i])[:6], obs[i], tau[i], z[i]))

    print("\n  by target, ranked on mean z2")
    ks = sorted(set(tgt), key=lambda k: -float((z[tgt == k] ** 2).mean()))
    print("  %-52s %5s %9s %9s" % ("target", "n", "mean z", "mean z2"))
    for k in ks[:top]:
        m = tgt == k
        print("  %-52s %5d %9.2f %9.1f"
              % (str(k)[:52], int(m.sum()), z[m].mean(), float((z[m] ** 2).mean())))

    stat = np.asarray([str(s) for s in p.stat])
    print("\n  by statistic")
    for k in sorted(set(stat)):
        m = stat == k
        print("  %-12s n %3d   mean z %+6.2f   mean z2 %8.1f   |z|>2 %3d"
              % (k, int(m.sum()), z[m].mean(), float((z[m] ** 2).mean()),
                 int((np.abs(z[m]) > 2).sum())))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--census", default="/scratch4/apopel1/jeliaso2/vpop/c123_*.npz")
    ap.add_argument("--mu-basis", default="basis_w_k16_123.npz")
    ap.add_argument("--n-cloud", type=int, default=250)
    ap.add_argument("--top", type=int, default=20)
    a = ap.parse_args()
    kw = dict(pinned=False, fix_s=True, fix_omega=("initial_tumour_diameter",),
              mu_basis=probe.VPOP / a.mu_basis)
    print("######## smoke, n_cloud=%d" % probe.SMOKE_CLOUD)
    try:
        run(probe.load(n_cloud=probe.SMOKE_CLOUD, **kw), a.census, 5)
    except Exception as exc:
        raise SystemExit("smoke pass failed at n_cloud=%d: %s: %s"
                         % (probe.SMOKE_CLOUD, type(exc).__name__, exc))
    print("\n######## real, n_cloud=%d" % a.n_cloud)
    run(probe.load(n_cloud=a.n_cloud, **kw), a.census, a.top)


if __name__ == "__main__":
    main()
