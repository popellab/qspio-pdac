"""Does dropping the frozen design move the mean rows on the real corpus?

0d5f2f8 replaced E[g(sample mean)] over the design with its second-order
expansion. Both estimate the same quantity, so the difference is the expansion's
O(n^-2) against the design's Monte Carlo at n_boot. The unit tests check that on
synthetic clouds; this checks it on the corpus, at the fitted phi, with eq:elig
on, which is where the pushforward is least like the uniform clouds a test uses.

The scale that matters is the row's own sd from V. A shift well inside it cannot
move a residual and the converged 122-row fit stands. A shift near it means the
fit has to be re-run before anything is read off it.

mean_row_scaled is wrapped to capture exactly what tau_row hands it, so the two
forms are compared on identical inputs rather than on a reconstruction.
"""
from __future__ import annotations

import sys
from pathlib import Path

import jax.numpy as jnp
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import probe  # noqa: E402
from tiltess import GATE  # noqa: E402
from residuals import _phi_hat  # noqa: E402
from qsp_inference.vpop import rows as st  # noqa: E402

CAP = []


def _capture():
    orig = st.mean_row_scaled

    def wrapped(x_sorted, spec, w_sorted=None):
        CAP.append((x_sorted, spec, w_sorted))
        return orig(x_sorted, spec, w_sorted=w_sorted)

    st.mean_row_scaled = wrapped
    return orig


def run(p, mu, omega, weighted):
    CAP.clear()
    orig = _capture()
    try:
        tau = np.asarray(p.tau(mu, omega, weighted=weighted), dtype=float)
    finally:
        st.mean_row_scaled = orig
    sd = np.asarray(p.sd, dtype=float)
    by_label = {lab: i for i, lab in enumerate(p.labels)}
    designs = p.problem.designs

    print(f"\n  weighted={weighted}: {len(CAP)} mean rows of {len(p.labels)}")
    print("    row                                       n   scale   "
          "|dtau|/sd     tau_new      tau_old")
    ratios = []
    for x_sorted, spec, w_sorted in CAP:
        lab = spec.label
        i = by_label.get(lab)
        d = designs.get(lab)
        if i is None or d is None:
            print(f"    {lab[:40]:<40} -- no row index or no design, skipped")
            continue
        old = float(st.bootstrap_row(
            x_sorted, d, lambda v: st.to_scale(jnp.mean(v), spec, jnp),
            w_sorted=w_sorted))
        new = float(tau[i])
        r = abs(new - old) / sd[i]
        ratios.append(r)
        print(f"    {lab[:40]:<40} {spec.n:4d} {spec.scale:>7}   {r:9.4f}  "
              f"{new:11.5g}  {old:11.5g}")
    if ratios:
        r = np.array(ratios)
        print(f"\n    |dtau|/sd over {r.size} mean rows: median {np.median(r):.4f}  "
              f"p90 {np.percentile(r, 90):.4f}  max {r.max():.4f}")
        print("    (the design's own Monte Carlo error is part of this, so the "
              "difference is an upper bound on the expansion's)")


if __name__ == "__main__":
    import argparse
    import glob

    ap = argparse.ArgumentParser()
    ap.add_argument("--n-cloud", type=int, default=1000)
    ap.add_argument("--fit", default="levels_08e_122")
    ap.add_argument("--mu-basis", default="basis_w_k16_122.npz")
    a = ap.parse_args()
    kw = dict(pinned=False, fix_s=True, fix_omega=("initial_tumour_diameter",),
              mu_basis=probe.VPOP / a.mu_basis, eligibility=True, gate=GATE)
    fit = probe.VPOP / a.fit

    print("######## smoke")
    ps = probe.load(n_cloud=probe.SMOKE_CLOUD, **kw)
    run(ps, jnp.asarray(ps.prior.mu_0), jnp.asarray(ps.prior.omega_0), True)

    print(f"\n######## real, n_cloud {a.n_cloud}")
    pr = probe.load(n_cloud=a.n_cloud, **kw)
    cs = {i: np.load(q, allow_pickle=True) for i, q in
          enumerate(sorted(glob.glob(str(fit / "chain_*.npz"))))}
    mu, omega, *_ = _phi_hat(pr.prior, cs, sorted(cs))
    run(pr, jnp.asarray(mu), jnp.asarray(omega), False)
    run(pr, jnp.asarray(mu), jnp.asarray(omega), True)
    print("\n### MEANSHIFT DONE")
