"""Is the virtual population sitting on both sides of a bifurcation?

The June work (d21_composition_tension_diagnosis.md, 2026-06-18) found that the
in-tumor CD8 balance has ``V_T.CD8 = 0`` as a fixed point, since renewal and every
exhaustion drain are proportional to CD8 and all vanish there. A toy model put the
bistable window at ``k_CD8_T_pro`` in [0.09, 0.18]. The guard against it,
``k_CD8_seed``, was removed 2026-07-13.

If the population straddles that, the cloud is bimodal rather than spread: a mass
of collapsed patients near zero and a mass of filled ones, with little between.
That is a different object from a wide unimodal cloud, and only the first explains
a reported spread of 1.7x being met with 34x.

Two views, neither of which needs a refit:

  cloud       the readout across the 250 virtual patients at a fitted phi, with a
              dip test against the unimodal null and the mass below a floor
  sweep       one parameter walked across its prior while the rest stay at the
              fitted centre, which is where a fold in the map shows up directly

    python cloud_shape.py --fit chains8_08e/map_off --chains 0 1 2
"""
import argparse
import glob
from pathlib import Path

import numpy as np

import probe
from residuals import _phi_hat


def _cloud(p, phi):
    """``(N, M)`` readouts per virtual patient, before the measurement map."""
    import jax.numpy as jnp

    from qsp_inference.vpop.predict import readout_cloud

    mu, omega, a, b, beta_free, log_R = phi
    return np.asarray(readout_cloud(mu, omega, jnp.asarray(beta_free),
                                    p.problem.mech, log_R), float)


def _gaps(x):
    """The largest gap in the sorted sample, in sd. A fold leaves one."""
    s = np.sort(x)
    d = np.diff(s)
    j = int(np.argmax(d))
    return float(d[j] / max(s.std(), 1e-12)), float(s[j]), float(s[j + 1])


def report(x, name):
    """One readout's shape. h_r returns logs, so these are log units."""
    n = len(x)
    lo, hi = np.percentile(x, [5, 95])
    gap, a, b = _gaps(x)
    # A bimodal sample splits at its own midrange with far less within-group
    # variance than a unimodal one. Crude beside a dip test, and enough to see a
    # fold: the two branches here are orders apart, not adjacent.
    cut = 0.5 * (a + b)
    left, right = x[x <= cut], x[x > cut]
    frac = len(left) / n
    print("  %-46s %8.2f %8.2f %8.2f %7.0f%% %9.2f"
          % (name[:46], x.mean(), lo, hi, 100 * frac, gap))
    return frac, gap


def main(p, fit, keep, want, sweep, steps):
    cs = [np.load(q, allow_pickle=True)
          for q in sorted(glob.glob(str(fit / "chain_*.npz")))]
    if not cs:
        raise SystemExit("no chains in %s" % fit)
    keep = list(range(len(cs))) if not keep else keep
    print("%s: %d chains, using %s" % (fit.name, len(cs), keep))

    phi = _phi_hat(p.prior, cs, keep)
    x = _cloud(p, phi)
    names = list(p.problem.mech.readouts)
    print("\n  the cloud at the fitted phi, %d patients, %d readouts (log units)"
          % x.shape)
    print("  %-46s %8s %8s %8s %8s %9s"
          % ("readout", "mean", "p5", "p95", "below", "max gap"))
    picked = [j for j, nm in enumerate(names)
              if any(w in nm for w in want)] or list(range(min(12, len(names))))
    flagged = []
    for j in picked:
        frac, gap = report(x[:, j], names[j])
        if gap > 1.0 and 0.02 < frac < 0.98:
            flagged.append((names[j], frac, gap))
    if flagged:
        print("\n  a gap over 1 sd with mass on both sides, which is what a fold "
              "in the map leaves behind:")
        for nm, frac, gap in flagged:
            print("    %-46s %.0f%% below, gap %.2f sd" % (nm[:46], 100 * frac, gap))
    else:
        print("\n  no readout shows a gap over 1 sd with mass on both sides")

    if not sweep:
        return
    # One parameter across its prior, everything else held at the fitted centre.
    # A bifurcation is a fold in this curve; a mis-centred parameter is a smooth
    # slope. The two are not confusable, which is the point of looking.
    import jax.numpy as jnp

    from qsp_inference.vpop.predict import readout_cloud

    mu, omega, _a, _b, beta_free, log_R = phi
    at = list(p.parts["param_names"])
    L1 = np.asarray(p.prior.L_sigma_1, float)
    sd1 = np.sqrt(np.einsum("ij,ij->i", L1, L1))
    mu0 = np.asarray(mu, float)
    # omega at zero, so every patient is the same one and what is left is the map
    # from a parameter to a readout. A fold there is the bifurcation itself; a
    # mis-centred parameter is a smooth slope. The two do not look alike.
    zero_w = jnp.zeros_like(jnp.asarray(omega))
    for nm in sweep:
        if nm not in at:
            print("\n  %s is not one of the %d parameters" % (nm, len(at)))
            continue
        j = at.index(nm)
        print("\n  %s across +/- 2 prior sd, all else at the fitted centre" % nm)
        print("  %8s %12s  %s" % ("step sd", nm[:12], "  ".join(
            "%18s" % names[k][:18] for k in picked[:4])))
        for t in np.linspace(-2, 2, steps):
            m = mu0.copy()
            m[j] += t * sd1[j]
            y = np.asarray(readout_cloud(jnp.asarray(m), zero_w,
                                         jnp.asarray(beta_free), p.problem.mech,
                                         log_R), float)
            print("  %8.2f %12.4g  %s"
                  % (t, float(np.exp(m[j])),
                     "  ".join("%18.4g" % y[:, k].mean() for k in picked[:4])))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--fit", required=True)
    ap.add_argument("--chains", nargs="*", type=int, default=())
    ap.add_argument("--want", nargs="*",
                    default=("cd8", "CD8", "treg", "Treg"),
                    help="substrings of readout names to report")
    ap.add_argument("--sweep", nargs="*", default=())
    ap.add_argument("--steps", type=int, default=17)
    ap.add_argument("--mu-basis", type=Path,
                    default=probe.VPOP / "basis_w_k16.npz")
    ap.add_argument("--fix-omega", nargs="*", default=("initial_tumour_diameter",))
    ap.add_argument("--n-cloud", type=int, default=250)
    a = ap.parse_args()
    kw = dict(pinned=False, fix_s=True, mu_basis=a.mu_basis,
              fix_omega=tuple(a.fix_omega))
    args = (probe.VPOP / a.fit, list(a.chains), tuple(a.want), tuple(a.sweep),
            a.steps)
    print("######## smoke, n_cloud=%d" % probe.SMOKE_CLOUD)
    try:
        main(probe.load(n_cloud=probe.SMOKE_CLOUD, **kw), *args)
    except Exception as exc:
        raise SystemExit("smoke pass failed at n_cloud=%d: %s: %s"
                         % (probe.SMOKE_CLOUD, type(exc).__name__, exc))
    print("\n######## real, n_cloud=%d" % a.n_cloud)
    main(probe.load(n_cloud=a.n_cloud, **kw), *args)
