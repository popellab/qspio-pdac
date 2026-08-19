"""Can any virtual patient reach what a row reports?

A row the cloud cannot span is not a fit that missed, it is a constraint the
model cannot feel, and the direction it would have pinned is then free. Ranks
every row by how far the observed value sits outside its own cloud, at the
plug-in and with the measurement map off, so what is measured is the mechanism's
reach and not eq:disc's.

    python reach.py --group '*cd8gzmb*' '*cd8exh*' '*treg_fraction*'
"""
from __future__ import annotations

import argparse
import fnmatch

import numpy as np

import probe


def run(p, groups):
    import jax.numpy as jnp

    from qsp_inference.vpop.predict import natural_cloud, readout_cloud

    mech = p.mech
    x = readout_cloud(jnp.asarray(p.prior.mu_0), jnp.asarray(p.prior.omega_0),
                      jnp.zeros(len(mech.beta_species)), mech,
                      jnp.asarray(p.prior.log_R_0))
    nat = np.asarray(natural_cloud(x, mech), dtype=float)   # (N, M)
    readouts = list(mech.readouts)
    ix = {r: i for i, r in enumerate(readouts)}

    specs = [sp for pl in p.problem.plans for cid in pl.cohort_ids
             for sp in p.problem.specs_by_cohort[cid]]
    obs = np.concatenate([np.asarray(y, float) for y in p.observed])

    # the row's observed value back in printed units, the same inversion
    # natural_cloud does, so the comparison is like for like
    def natural(v, sp):
        if sp.scale == "log":
            return float(np.exp(v))
        if sp.scale == "logit":
            return float(1.0 / (1.0 + np.exp(-v)))
        return float(np.sinh(v) * sp.scale_ref)

    rows = []
    for i, sp in enumerate(specs):
        j = ix.get(sp.target_id)
        if j is None:
            continue
        c = nat[:, j]
        c = c[np.isfinite(c)]
        if not len(c):
            continue
        y = natural(obs[i], sp)
        lo, hi = float(c.min()), float(c.max())
        # how far outside, as a multiple of the cloud's own span. 0 means the
        # cloud contains it.
        if y < lo:
            out = (lo - y) / max(hi - lo, 1e-30)
        elif y > hi:
            out = (y - hi) / max(hi - lo, 1e-30)
        else:
            out = 0.0
        frac_below = float((c < y).mean())
        rows.append((out, str(p.labels[i]), y, lo,
                     float(np.percentile(c, 50)), hi, frac_below, len(c)))

    print("\n  %d rows against a %d-patient cloud at (mu_0, omega_0), "
          "eq:disc off" % (len(rows), nat.shape[0]))
    unreach = [r for r in rows if r[0] > 0]
    print("  %d rows sit OUTSIDE their cloud entirely" % len(unreach))

    hdr = ("%-44s %10s %10s %10s %10s %7s" %
           ("row", "observed", "cloud min", "cloud med", "cloud max", "%below"))
    print("\n  the ten least reachable rows")
    print("  " + hdr)
    for r in sorted(rows, key=lambda r: -r[0])[:10]:
        print("  %-44s %10.4g %10.4g %10.4g %10.4g %6.1f%%"
              % (r[1][:44], r[2], r[3], r[4], r[5], 100 * r[6]))

    for g in groups:
        sel = [r for r in rows if fnmatch.fnmatch(r[1], g)]
        if not sel:
            print("\n  %s matched no rows" % g)
            continue
        print("\n  %s" % g)
        print("  " + hdr)
        for r in sel:
            print("  %-44s %10.4g %10.4g %10.4g %10.4g %6.1f%%"
                  % (r[1][:44], r[2], r[3], r[4], r[5], 100 * r[6]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--group", nargs="*",
                    default=("*cd8gzmb*", "*cd8exh*", "*treg_fraction_baseline*"))
    ap.add_argument("--n-cloud", type=int, default=2000)
    a = ap.parse_args()
    kw = dict(pinned=False, fix_s=True, fix_omega=("initial_tumour_diameter",))
    print("######## smoke, n_cloud=%d" % probe.SMOKE_CLOUD)
    try:
        run(probe.load(n_cloud=probe.SMOKE_CLOUD, **kw), tuple(a.group))
    except Exception as exc:
        raise SystemExit("smoke pass failed at n_cloud=%d: %s: %s"
                         % (probe.SMOKE_CLOUD, type(exc).__name__, exc))
    print("\n######## real, n_cloud=%d" % a.n_cloud)
    run(probe.load(n_cloud=a.n_cloud, **kw), tuple(a.group))


if __name__ == "__main__":
    main()
