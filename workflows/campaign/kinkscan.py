"""Is the eligibility-weighted log density C1?

``rows.py:699`` interpolates the weighted quantile function with ``jnp.interp``,
which is piecewise linear: the directional derivative jumps every time a frozen
``u`` crosses a knot, and the knots move with ``phi``. If that is what collapsed
the step size, a fine scan along a line in ``mu`` shows spikes in the first
difference of the gradient on the weighted arm and none on the unweighted one,
and the spike count scales with ``n_cloud`` because the knots do.

Both arms come off one build, so the weight is the only difference.

READ THIS BEFORE TRUSTING THE SCALING TEST. It cleared ``jnp.interp``, and that
was wrong. The count of points past 10x the median FALLS with ``n_cloud`` even
when crossings drive everything: a member's mass goes like 1/N, so each
individual crossing shrinks below the threshold as they multiply. The real
source was the sort, whose crossings go as N^2 and are dense enough that the
median IS the kinks, leaving nothing to spike above. A test for ISOLATED kinks
cannot see dense ones, and this is that test.

Use ``adjmass`` for the quantity that actually sets the step size, and
``rowattr`` to charge roughness to rows. This one is still worth running to rule
a C1 defect IN -- a large max/median with points past 100x is real evidence --
but never to rule one out.
"""
from __future__ import annotations

import sys
from pathlib import Path

import jax
import jax.numpy as jnp
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import probe  # noqa: E402

GATE = probe.VPOP / "gates" / "gate_08d_wd1e-3.npz"
BASIS = probe.VPOP / "basis_w_k16_122.npz"


def _direction(p, seed=0):
    """A unit direction in ``mu``, inside the fit's basis so the line is one the
    fit can actually move along."""
    mu0 = np.asarray(p.prior.mu_0, dtype=float)
    d = np.load(BASIS, allow_pickle=True)
    B = np.asarray(d["B"], dtype=float)
    if B.shape[0] != mu0.size:            # stored k x P
        B = B.T
    rng = np.random.default_rng(seed)
    v = B @ rng.standard_normal(B.shape[1])
    n = np.linalg.norm(v)
    if n == 0:
        raise SystemExit("basis gave a zero direction")
    return jnp.asarray(v / n)


def _scan(p, d, weighted, half, npts, chunk=25):
    """``(t, value, directional derivative)`` along ``mu_0 + t d``."""
    mu0 = jnp.asarray(p.prior.mu_0)
    om0 = jnp.asarray(p.prior.omega_0)

    def f(t):
        return p.loglik(mu0 + t * d, om0, weighted=weighted)

    vg = jax.jit(jax.vmap(jax.value_and_grad(f)))
    ts = np.linspace(-half, half, npts)
    vals, grads = [], []
    for i in range(0, npts, chunk):
        v, g = vg(jnp.asarray(ts[i:i + chunk]))
        vals.append(np.asarray(v))
        grads.append(np.asarray(g))
    return ts, np.concatenate(vals), np.concatenate(grads)


def _report(tag, ts, vals, grads):
    """A kink is a spike in |dg|. Smooth: |dg| ~ h|g''|, slowly varying, so the
    max sits near the median. Kinked: isolated spikes orders above it."""
    dg = np.abs(np.diff(grads))
    med = float(np.median(dg))
    mx = float(np.max(dg))
    ratio = mx / med if med > 0 else float("inf")
    n10 = int(np.sum(dg > 10 * med))
    n100 = int(np.sum(dg > 100 * med))
    print(f"  {tag:<22} grad {grads.min():+.4g} .. {grads.max():+.4g}   "
          f"|dg| med {med:.3g} max {mx:.3g}  max/med {ratio:8.1f}   "
          f"spikes >10x {n10:5d}  >100x {n100:5d}")
    return dict(ts=ts, vals=vals, grads=grads, med=med, max=mx,
                ratio=ratio, n10=n10, n100=n100)


def run(n_cloud, half, npts, out=None):
    print(f"\n#### n_cloud {n_cloud}, {npts} points over t in "
          f"[{-half:+g}, {half:+g}]  (step {2 * half / (npts - 1):.3g})",
          flush=True)
    p = probe.load(n_cloud=n_cloud, eligibility=True, gate=GATE)
    if p.mech.w_fn is None:
        raise SystemExit("no w_fn on the mechanism: the gate did not load, so "
                         "the weighted arm would silently be the unweighted one")
    d = _direction(p)
    saved = {}
    for weighted in (False, True):
        ts, vals, grads = _scan(p, d, weighted, half, npts)
        tag = "weighted" if weighted else "unweighted"
        saved[tag] = _report(f"{tag} (n={n_cloud})", ts, vals, grads)
    if out is not None:
        np.savez(out, **{f"{k}_{f}": v[f] for k, v in saved.items()
                         for f in ("ts", "vals", "grads")})
    return saved


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--half", type=float, default=0.02)
    ap.add_argument("--npts", type=int, default=2001)
    ap.add_argument("--clouds", type=int, nargs="+", default=[64, 256])
    ap.add_argument("--out-dir", type=Path, default=None)
    ap.add_argument("--smoke", action="store_true")
    a = ap.parse_args()

    if a.smoke:
        run(probe.SMOKE_CLOUD, a.half, 41)
        raise SystemExit(0)

    res = {}
    for n in a.clouds:
        out = None if a.out_dir is None else a.out_dir / f"kink_{n}.npz"
        if a.out_dir is not None:
            a.out_dir.mkdir(parents=True, exist_ok=True)
        res[n] = run(n, a.half, a.npts, out)

    print("\n#### does the kink count scale with n_cloud?")
    print("  n_cloud   weighted >10x   unweighted >10x   ratio to smallest")
    base = min(res)
    for n in sorted(res):
        w = res[n]["weighted"]["n10"]
        u = res[n]["unweighted"]["n10"]
        r = w / res[base]["weighted"]["n10"] if res[base]["weighted"]["n10"] else float("nan")
        print(f"  {n:7d}   {w:13d}   {u:15d}   {r:17.2f}")
    print("\n### KINKSCAN DONE")
