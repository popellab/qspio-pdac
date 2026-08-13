"""Does the tilt shrink the thing that actually sets the step size?

The crossing jump in a row's derivative is (m_k - m_k+1)(xdot_i - xdot_j), where
m is the eq:elig mass carried by members ADJACENT IN THAT ROW'S SORT. ESS is a
global summary and does not see those local ratios: the gate sits at ESS/N 0.48
at the fitted phi while the step size collapses 5000x, so ESS is not the
mechanism and the tilt's 18% on it settles nothing.

xdot is a property of the cloud and phi, identical under either weighting, so the
ratio of jump sizes between w and w~ IS the ratio of their adjacent mass gaps.
That makes this a fair comparison without differentiating anything.

Sorting is done on the readout columns rather than the rows. Every row is a
monotone map of one column (eq:obs's scale, then eq:disc's affine), and a
monotone map preserves the order, so the permutation is the same one the rows use.

The scale: shares are normalised so a uniform cloud gives every member 1, hence
an adjacent gap of 0. A gap of 1 means two neighbours differ by a whole member's
worth of mass. The unweighted path's gap is O(1/N) by construction.
"""
from __future__ import annotations

import sys
from pathlib import Path

import jax.numpy as jnp
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import probe  # noqa: E402
from tiltess import GATE, _A_window, _conditional_ld, _ess, _gate_parts  # noqa: E402
from residuals import _phi_hat  # noqa: E402
from jax.scipy.stats import norm  # noqa: E402


def _gaps(w, order):
    """N * |w_k - w_k+1| / sum(w) down one column's sort order."""
    ws = w[order]
    return np.abs(np.diff(ws)) * ws.size / ws.sum()


def run(p, at, label):
    g = _gate_parts(GATE)
    d = g["gate_idx"]
    if at is None:
        mu, omega = jnp.asarray(p.prior.mu_0), jnp.asarray(p.prior.omega_0)
    else:
        mu, omega = jnp.asarray(at[0]), jnp.asarray(at[1])

    from qsp_inference.vpop.predict import patient_cloud, readout_cloud
    vartheta = patient_cloud(mu, omega, p.mech)
    x = np.asarray(readout_cloud(mu, omega, jnp.zeros(len(p.mech.beta_species)),
                                 p.mech, jnp.asarray(p.prior.log_R_0)))

    w_now = np.asarray(p.mech.w_fn(vartheta), dtype=float)
    A, m_lo, m_hi = _A_window(g, vartheta)
    m0, s0 = _conditional_ld(p.mech, mu, omega, d)
    tot = float(np.sqrt(s0 ** 2 + g["sigma"] ** 2))
    Z = norm.cdf((m_hi - m0) / tot) - norm.cdf((m_lo - m0) / tot)
    w_tilt = np.asarray(A * jnp.clip(Z, 1e-12, 1.0), dtype=float)
    unif = np.ones_like(w_now)

    n, M = x.shape
    print(f"\n  --- {label}   N {n}, {M} readout columns")
    print(f"    ESS/N   w {_ess(w_now)/n:.3f}   w~ {_ess(w_tilt)/n:.3f}")
    print("\n    adjacent mass gap, over every column's sort order")
    print("    weighting       median      p90       p99      max     mean")
    out = {}
    for tag, w in (("uniform   ", unif), ("w  (today)", w_now),
                   ("w~ (tilt) ", w_tilt)):
        allg = np.concatenate([_gaps(w, np.argsort(x[:, m])) for m in range(M)])
        out[tag] = allg
        print("    %s  %9.4f %8.4f %9.4f %8.3f %8.4f"
              % (tag, np.median(allg), np.percentile(allg, 90),
                 np.percentile(allg, 99), allg.max(), allg.mean()))
    a, b = out["w  (today)"], out["w~ (tilt) "]
    print("\n    tilt / today:  median %.3f   p90 %.3f   p99 %.3f   mean %.3f"
          % (np.median(b) / np.median(a), np.percentile(b, 90) / np.percentile(a, 90),
             np.percentile(b, 99) / np.percentile(a, 99), b.mean() / a.mean()))
    print("    today / uniform (the gap the gate opens): mean %.1f x"
          % (a.mean() / max(out["uniform   "].mean(), 1e-300)))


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

    def fitted(p):
        cs = {i: np.load(q, allow_pickle=True) for i, q in
              enumerate(sorted(glob.glob(str(fit / "chain_*.npz"))))}
        mu, omega, *_ = _phi_hat(p.prior, cs, sorted(cs))
        return mu, omega

    print("######## smoke")
    ps = probe.load(n_cloud=probe.SMOKE_CLOUD, **kw)
    run(ps, fitted(ps), "fitted phi")
    print(f"\n######## real, n_cloud {a.n_cloud}")
    pr = probe.load(n_cloud=a.n_cloud, **kw)
    run(pr, None, "plug-in")
    run(pr, fitted(pr), "fitted phi")
    print("\n### ADJMASS DONE")
