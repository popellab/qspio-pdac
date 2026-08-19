"""How much does eq:elig move the rows, at the point the fit actually reached?

The fit ran unweighted, so every row is a functional of the whole cloud. The
corpus is diagnosed PDAC, so every observed row is a functional of the eligible
part of it, and at the fitted posterior only 22.9% of the population is eligible.
Gating at emission and gating in the fit therefore cannot both be right.

This does not argue it. Same phi, same cloud, tau computed with and without the
weight, against the same observed rows:

  d = tau_weighted - tau_unweighted, on the row's own scale
  z under each, so the question is not "do they differ" but "which is closer"

Three readings, and they call for different things:
  weighted ~ unweighted        the gate does not reach the rows; gate at
                               emission and nothing else changes
  weighted closer to observed  the unweighted fit is biased and the refit with
                               --eligibility is the honest answer
  weighted further             the fit absorbed the gate into phi, and gating at
                               emission undoes a compensation it relies on

    python eliggap.py --fit levels_08e_122 --mu-basis basis_w_k16_122.npz
"""
from __future__ import annotations

import argparse
import glob

import numpy as np
from scipy.linalg import solve_triangular

import probe
from residuals import _phi_hat


def _z(p, tau, obs_blocks):
    out, off = [], 0
    for y, L in zip(obs_blocks, p.cov.chol):
        k = len(np.asarray(y, float))
        r = np.asarray(y, float) - tau[off:off + k]
        out.append(solve_triangular(np.asarray(L, float), r, lower=True))
        off += k
    return np.concatenate(out)


def run(p, fit, top):
    cs = {i: np.load(q, allow_pickle=True) for i, q in
          enumerate(sorted(glob.glob(str(fit / "chain_*.npz"))))}
    if not cs:
        raise SystemExit("no chains in %s" % fit)
    phi = _phi_hat(p.prior, cs, sorted(cs))
    mu, omega, a, b, beta_free, log_R = phi
    if p.mech.w_fn is None:
        raise SystemExit("probe built without eligibility, so there is no w_fn "
                         "and nothing to compare; load with eligibility=True")

    t_w = np.asarray(p.tau(mu, omega, a=a, b=b, log_R=log_R, weighted=True),
                     dtype=float)
    t_u = np.asarray(p.tau(mu, omega, a=a, b=b, log_R=log_R, weighted=False),
                     dtype=float)
    obs = np.concatenate([np.asarray(y, float) for y in p.observed])
    z_w, z_u = _z(p, t_w, p.observed), _z(p, t_u, p.observed)
    d = t_w - t_u
    labels = [str(x) for x in p.labels]
    stat = [str(s) for s in p.stat]

    from qsp_inference.vpop.predict import patient_cloud
    import jax.numpy as jnp
    w = np.asarray(p.mech.w_fn(patient_cloud(jnp.asarray(mu), jnp.asarray(omega),
                                             p.mech)), dtype=float)
    ess = float(w.sum() ** 2 / max((w ** 2).sum(), 1e-30))
    print("\n  eligibility over the %d-member cloud at the fitted phi:"
          % len(w))
    print("    mean w %.3f, median %.3f, effective members %.1f of %d"
          % (w.mean(), np.median(w), ess, len(w)))

    print("\n  sum z2 unweighted %8.1f   weighted %8.1f" %
          ((z_u ** 2).sum(), (z_w ** 2).sum()))
    print("  rows |z|>2  unweighted %4d   weighted %4d  of %d"
          % (int((np.abs(z_u) > 2).sum()), int((np.abs(z_w) > 2).sum()), len(z_u)))
    better = int((np.abs(z_w) < np.abs(z_u)).sum())
    print("  weighted is closer to observed on %d of %d rows" % (better, len(z_u)))
    print("  |tau_w - tau_u| on the fit's scale: median %.3f  p90 %.3f  max %.3f"
          % (np.median(np.abs(d)), np.percentile(np.abs(d), 90),
             np.abs(d).max()))

    print("\n  the %d rows eq:elig moves most" % top)
    print("  %-46s %6s %9s %9s %8s %8s"
          % ("row", "stat", "tau unw", "tau wtd", "z unw", "z wtd"))
    for i in np.argsort(-np.abs(d))[:top]:
        print("  %-46s %6s %9.4g %9.4g %+8.2f %+8.2f"
              % (labels[i][:46], stat[i][:6], t_u[i], t_w[i], z_u[i], z_w[i]))

    st = np.asarray(stat)
    print("\n  by statistic, mean |tau_w - tau_u|")
    for k in sorted(set(stat)):
        m = st == k
        print("    %-12s n %3d   %8.3f   sum z2 unw %8.1f  wtd %8.1f"
              % (k, int(m.sum()), float(np.mean(np.abs(d[m]))),
                 float((z_u[m] ** 2).sum()), float((z_w[m] ** 2).sum())))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fit", default="levels_08e_122")
    ap.add_argument("--mu-basis", default="basis_w_k16_122.npz")
    ap.add_argument("--n-cloud", type=int, default=250)
    ap.add_argument("--top", type=int, default=15)
    a = ap.parse_args()
    kw = dict(pinned=False, fix_s=True, fix_omega=("initial_tumour_diameter",),
              mu_basis=probe.VPOP / a.mu_basis, eligibility=True)
    fit = probe.VPOP / a.fit
    print("######## smoke, n_cloud=%d" % probe.SMOKE_CLOUD)
    try:
        run(probe.load(n_cloud=probe.SMOKE_CLOUD, **kw), fit, 3)
    except Exception as exc:
        raise SystemExit("smoke pass failed at n_cloud=%d: %s: %s"
                         % (probe.SMOKE_CLOUD, type(exc).__name__, exc))
    print("\n######## real, n_cloud=%d" % a.n_cloud)
    run(probe.load(n_cloud=a.n_cloud, **kw), fit, a.top)


if __name__ == "__main__":
    main()
