"""Which parameters move which rows, and which move none at all.

S[i,j] is how many of row i's own sd the prediction moves when mu_j moves one
prior sd. Dimensionless on both axes, so a wide-prior parameter with a small
derivative is not mistaken for an inert one.

A parameter whose whole column is near zero is invisible to the corpus: its
posterior is its prior, and it costs the sampler a dimension and a share of every
trajectory's U-turn for nothing. Those are the candidates to pin.

    python sens.py [fit_dir]        # default: at the prior, no discrepancy
"""
import argparse
from pathlib import Path

import numpy as np

import probe

SITES = ("mu", "omega", "a", "b", "log_R")


def load_point(fit_dir: Path):
    cs = [np.load(q, allow_pickle=True) for q in sorted(fit_dir.glob("chain_*.npz"))]
    if not cs:
        raise SystemExit("no chains in %s" % fit_dir)
    pt = {k: np.concatenate([np.asarray(c[k], float) for c in cs],
                            axis=0).mean(axis=0) for k in SITES}
    return pt, [str(n) for n in np.asarray(cs[0]["param_names"])], \
        np.asarray(cs[0]["prior_sd_1"], float), len(cs)


def sens(p, fit_dir=None):
    import jax
    import jax.numpy as jnp

    names = [str(n) for n in p.parts["param_names"]] \
        if "param_names" in p.parts else None
    sd_1 = None
    if fit_dir is not None:
        pt, names, sd_1, n_ch = load_point(fit_dir)
        mu, om = jnp.asarray(pt["mu"]), jnp.asarray(pt["omega"])
        kw = dict(a=jnp.asarray(pt["a"]), b=jnp.asarray(pt["b"]),
                  log_R=jnp.asarray(pt["log_R"]))
        print("=== at %s, %d chains ===" % (fit_dir.name, n_ch))
    else:
        mu = jnp.asarray(p.prior.mu_0)
        om = jnp.asarray(p.prior.omega_0)
        kw = dict(log_R=jnp.asarray(p.prior.log_R_0))
        print("=== at the prior, eq:disc the identity ===")
    if sd_1 is None:
        # prior sd of mu, recovered from L_sigma_1's row norms
        L = np.asarray(p.prior.L_sigma_1)
        sd_1 = np.sqrt((L ** 2).sum(axis=1))
    if names is None:
        names = ["p%03d" % j for j in range(len(sd_1))]

    specs = [s for plan in p.problem.plans for cid in plan.cohort_ids
             for s in p.problem.specs_by_cohort[cid]]
    row_sd = np.asarray(p.sd)

    J = np.asarray(jax.jacrev(lambda m: p.tau(m, om, **kw))(mu))
    print("jacobian %s, non-finite %d" % (J.shape, int((~np.isfinite(J)).sum())))

    # row sd moved per prior sd of the parameter
    S = np.abs(J) * sd_1[None, :] / row_sd[:, None]
    S = np.nan_to_num(S, nan=0.0, posinf=0.0, neginf=0.0)
    peak = S.max(axis=0)
    tot = np.sqrt((S ** 2).sum(axis=0))

    print("\n=== how much of the corpus each parameter can move ===")
    for t in (1e-6, 1e-4, 1e-3, 1e-2, 0.05, 0.1, 0.25, 1.0):
        print("  peak sensitivity < %-7g : %3d of %d parameters"
              % (t, int((peak < t).sum()), len(peak)))

    order = np.argsort(peak)
    print("\n=== the 25 most inert ===")
    print("  %-42s %10s %10s" % ("parameter", "peak", "l2"))
    for j in order[:25]:
        print("  %-42s %10.3e %10.3e" % (names[j][:42], peak[j], tot[j]))

    print("\n=== the 12 most influential, for scale ===")
    print("  %-42s %10s %10s  %s" % ("parameter", "peak", "l2", "row it moves most"))
    for j in order[::-1][:12]:
        i = int(np.argmax(S[:, j]))
        print("  %-42s %10.3f %10.3f  %s/%s"
              % (names[j][:42], peak[j], tot[j], specs[i].target_id[:28],
                 specs[i].stat))

    # The coordinates the fit could not converge, against their reach.
    watch = ["HMGB1_50", "HMGB1_50_ID", "CXCL13_50_TLA", "k_C1_growth",
             "phi_col_max", "p1_II_50", "rho_Mac_max", "f_apCAF_of_total",
             "f_iCAF_of_non_apCAF", "f_stroma_max", "k_myCAF_to_iCAF",
             "N_IL2_CD4", "f_IL6_iCAF", "k_MDSC_rec"]
    print("\n=== the unconverged coordinates ===")
    print("  %-42s %10s %10s %8s" % ("parameter", "peak", "l2", "rank"))
    rank = {int(j): r for r, j in enumerate(order[::-1])}
    for w in watch:
        if w in names:
            j = names.index(w)
            print("  %-42s %10.4f %10.4f %5d/%d"
                  % (w, peak[j], tot[j], rank[j] + 1, len(peak)))
        else:
            print("  %-42s  not in param_names" % w)

    print("\n=== a pin list at peak < 0.01 ===")
    pin = [names[j] for j in np.flatnonzero(peak < 0.01)]
    print("  %d parameters, %.1f%% of the vector" % (len(pin), 100 * len(pin) / len(peak)))
    print("  " + " ".join(pin))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("fit", nargs="?", type=Path, default=None)
    a = ap.parse_args()
    fit = None if a.fit is None else (
        a.fit if a.fit.is_absolute() else probe.VPOP / a.fit)
    probe.smoke(sens, fit)
