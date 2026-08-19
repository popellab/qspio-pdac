"""Which rows carry the weighted target's roughness?

``kinkscan`` differentiated the summed log density and found the weighted arm
5-14x rougher in the median plus real sharp features (209 and 66 points past
100x the median, against 7 and 1 unweighted). It cleared ``jnp.interp`` as the
source, since the spike count fell with ``n_cloud`` rather than rising, and left
the sharp features unattributed.

This differentiates each row's ``tau`` on its own along the same line, so the
roughness can be charged to rows rather than to the corpus as a whole. The
corpus splits by which path a statistic takes: a quantile goes through
``quantile_mass_w`` -> ``_beta_tail``, a polynomial in the cumulative weights,
while sd/mean/se/min/max go through ``bootstrap_row`` and its interpolation. If
the sharp features sit in the second group the estimator is implicated; if they
are spread over both, the cause is upstream in ``w`` itself.

Forward mode: ``t`` is scalar, so one ``jvp`` gives every row's derivative at
once. Same direction and same build as ``kinkscan``, so the two are comparable.
"""
from __future__ import annotations

import sys
from pathlib import Path

import jax
import jax.numpy as jnp
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import probe  # noqa: E402
from kinkscan import GATE, _direction  # noqa: E402


def _row_scan(p, d, weighted, half, npts, chunk=25):
    """``(t, tau, dtau/dt)`` with tau and its derivative per row."""
    mu0 = jnp.asarray(p.prior.mu_0)
    om0 = jnp.asarray(p.prior.omega_0)

    def f(t):
        return p.tau(mu0 + t * d, om0, weighted=weighted)

    jvp = jax.jit(jax.vmap(lambda t: jax.jvp(f, (t,), (jnp.ones((), t.dtype),))))
    ts = np.linspace(-half, half, npts)
    taus, dts = [], []
    for i in range(0, npts, chunk):
        tau, dt = jvp(jnp.asarray(ts[i:i + chunk]))
        taus.append(np.asarray(tau))
        dts.append(np.asarray(dt))
    return ts, np.concatenate(taus), np.concatenate(dts)


def _per_row(dt):
    """Per row: median |dg|, max |dg|, max/med, and counts past 10x and 100x."""
    dg = np.abs(np.diff(dt, axis=0))           # (npts-1, R)
    med = np.median(dg, axis=0)
    mx = np.max(dg, axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(med > 0, mx / med, np.inf)
    n10 = np.sum(dg > 10 * med[None, :], axis=0)
    n100 = np.sum(dg > 100 * med[None, :], axis=0)
    return med, mx, ratio, n10, n100


def _by_stat(p, med, ratio, n100, tag):
    stats = sorted(set(p.stat))
    print(f"\n  by statistic ({tag})")
    print("    stat          rows   med(|dg| med)   max(max/med)   rows past 100x   "
          "total >100x")
    for s in stats:
        ix = [i for i, v in enumerate(p.stat) if v == s]
        rows_hit = int(np.sum(n100[ix] > 0))
        print(f"    {s:<12} {len(ix):5d}   {np.median(med[ix]):13.4g}   "
              f"{np.max(ratio[ix]):12.1f}   {rows_hit:14d}   {int(np.sum(n100[ix])):11d}")


def run(n_cloud, half, npts, out=None):
    print(f"\n{'=' * 78}\n#### n_cloud {n_cloud}, {npts} points over "
          f"t in [{-half:+g}, {half:+g}]", flush=True)
    p = probe.load(n_cloud=n_cloud, eligibility=True, gate=GATE)
    if p.mech.w_fn is None:
        raise SystemExit("no w_fn: the gate did not load, so both arms would "
                         "be the unweighted one")
    d = _direction(p)

    res = {}
    for weighted in (False, True):
        ts, tau, dt = _row_scan(p, d, weighted, half, npts)
        med, mx, ratio, n10, n100 = _per_row(dt)
        tag = "weighted" if weighted else "unweighted"
        res[tag] = dict(med=med, mx=mx, ratio=ratio, n10=n10, n100=n100, dt=dt)
        print(f"\n  {tag}: {int(np.sum(n100))} row-points past 100x, "
              f"over {int(np.sum(n100 > 0))} of {len(med)} rows")
        _by_stat(p, med, ratio, n100, tag)

    w, u = res["weighted"], res["unweighted"]
    # What the weight adds, per row. A row whose own tau is already rough
    # unweighted is not evidence about eq:elig.
    with np.errstate(divide="ignore", invalid="ignore"):
        lift = np.where(u["med"] > 0, w["med"] / u["med"], np.inf)
    order = np.argsort(-w["n100"])
    print("\n  the 20 rows carrying the weighted arm's sharp features")
    print("    row                                              stat     >100x   "
          "max/med   med lift over unweighted")
    for i in order[:20]:
        print(f"    {p.labels[i][:46]:<46} {p.stat[i]:<8} {int(w['n100'][i]):6d}   "
              f"{w['ratio'][i]:8.1f}   {lift[i]:22.2f}")

    order2 = np.argsort(-lift)
    print("\n  the 20 rows the weight roughens most (median |dg| lift)")
    print("    row                                              stat        lift   "
          "wtd med    unw med")
    for i in order2[:20]:
        print(f"    {p.labels[i][:46]:<46} {p.stat[i]:<8} {lift[i]:10.2f}   "
              f"{w['med'][i]:.4g}   {u['med'][i]:.4g}")

    if out is not None:
        out.parent.mkdir(parents=True, exist_ok=True)
        np.savez(out, labels=np.array(p.labels), stat=np.array(p.stat),
                 **{f"{k}_{f}": v[f] for k, v in res.items()
                    for f in ("med", "mx", "ratio", "n10", "n100")})
    return res


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--n-cloud", type=int, default=256)
    ap.add_argument("--halves", type=float, nargs="+", default=[0.05, 0.5])
    ap.add_argument("--npts", type=int, default=4001)
    ap.add_argument("--out-dir", type=Path, default=None)
    ap.add_argument("--smoke", action="store_true")
    a = ap.parse_args()

    if a.smoke:
        run(probe.SMOKE_CLOUD, 0.05, 41)
        raise SystemExit(0)

    for h in a.halves:
        out = None if a.out_dir is None else a.out_dir / f"rowattr_{h}.npz"
        run(a.n_cloud, h, a.npts, out)
    print("\n### ROWATTR DONE")
