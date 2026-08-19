"""How many directions the corpus constrains, and which parameters span them.

S[i,j] is how many of row i's own sd the prediction moves when mu_j moves one
prior sd, so its singular values are in units of "corpus sd per prior sd" and the
spectrum is directly the question: how many independent things can 138 rows say
about 271 parameters.

Column-pivoted QR on S then picks a concrete subset spanning the leading
subspace. Pivoting order is a property of S, not a preference, so the set is
reproducible rather than hand-chosen.

    python rank.py [fit_dir]
"""
import argparse
from pathlib import Path

import numpy as np

import probe

SITES = ("mu", "omega", "a", "b", "log_R")


def rank(p, fit_dir=None):
    import jax
    import jax.numpy as jnp

    names = [str(n) for n in p.parts["param_names"]]
    L = np.asarray(p.prior.L_sigma_1)
    sd_1 = np.sqrt((L ** 2).sum(axis=1))

    if fit_dir is not None:
        cs = [np.load(q, allow_pickle=True) for q in sorted(fit_dir.glob("chain_*.npz"))]
        pt = {k: np.concatenate([np.asarray(c[k], float) for c in cs],
                                axis=0).mean(axis=0) for k in SITES}
        mu, om = jnp.asarray(pt["mu"]), jnp.asarray(pt["omega"])
        kw = dict(a=jnp.asarray(pt["a"]), b=jnp.asarray(pt["b"]),
                  log_R=jnp.asarray(pt["log_R"]))
        print("=== at %s, %d chains ===" % (fit_dir.name, len(cs)))
    else:
        mu, om = jnp.asarray(p.prior.mu_0), jnp.asarray(p.prior.omega_0)
        kw = dict(log_R=jnp.asarray(p.prior.log_R_0))
        print("=== at the prior, eq:disc the identity ===")

    row_sd = np.asarray(p.sd)
    J = np.asarray(jax.jacrev(lambda m: p.tau(m, om, **kw))(mu))
    S = J * sd_1[None, :] / row_sd[:, None]
    S = np.nan_to_num(S, nan=0.0, posinf=0.0, neginf=0.0)
    print("S %s  non-finite in J: %d" % (S.shape, int((~np.isfinite(J)).sum())))

    U, sv, Vt = np.linalg.svd(S, full_matrices=False)
    tot = (sv ** 2).sum()
    cum = np.cumsum(sv ** 2) / tot
    print("\n=== spectrum: singular values of S ===")
    print("  %4s %12s %10s %10s" % ("k", "sigma_k", "sigma_k/s1", "cum var"))
    for k in list(range(min(30, len(sv)))) + \
            [i for i in (39, 49, 69, 99, len(sv) - 1) if i < len(sv) and i >= 30]:
        print("  %4d %12.4f %10.2e %9.4f" % (k + 1, sv[k], sv[k] / sv[0], cum[k]))

    print("\n=== effective rank ===")
    for c in (0.90, 0.95, 0.99, 0.999):
        print("  directions for %.1f%% of the variance: %3d"
              % (100 * c, int(np.searchsorted(cum, c) + 1)))
    for t in (1e-1, 1e-2, 1e-3):
        print("  sigma_k/sigma_1 > %-6g               : %3d" % (t, int((sv / sv[0] > t).sum())))
    # Participation ratio: a spectrum-shape rank that needs no cutoff.
    pr = (sv ** 2).sum() ** 2 / (sv ** 4).sum()
    print("  participation ratio (no cutoff needed) : %6.1f" % pr)

    print("\n=== column-pivoted QR: a subset spanning the leading subspace ===")
    import scipy.linalg as sla
    _, _, piv = sla.qr(S, pivoting=True, mode="economic")
    for k in (10, 15, 20, 25, 30, 40, 50):
        sel = piv[:k]
        # how much of S's action the chosen columns reproduce
        A = S[:, sel]
        proj = A @ np.linalg.pinv(A) @ S
        frac = 1.0 - np.linalg.norm(S - proj) ** 2 / np.linalg.norm(S) ** 2
        print("  first %2d pivots explain %.4f of ||S||_F^2" % (k, frac))

    for k in (20, 30):
        print("\n  --- the %d-parameter set ---" % k)
        sel = sorted(piv[:k], key=lambda j: -np.abs(S[:, j]).max())
        print("  " + ",".join(names[j] for j in sel))

    print("\n=== rows: how much of the corpus each direction reads ===")
    specs = [s for plan in p.problem.plans for cid in plan.cohort_ids
             for s in p.problem.specs_by_cohort[cid]]
    for k in range(6):
        i = int(np.argmax(np.abs(U[:, k])))
        top = np.argsort(-np.abs(Vt[k]))[:3]
        print("  dir %d  sigma %8.3f  loudest row %-34s  params %s"
              % (k + 1, sv[k], (specs[i].target_id[:26] + "/" + specs[i].stat)[:34],
                 ", ".join(names[j][:18] for j in top)))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("fit", nargs="?", type=Path, default=None)
    a = ap.parse_args()
    fit = None if a.fit is None else (
        a.fit if a.fit.is_absolute() else probe.VPOP / a.fit)
    probe.smoke(rank, fit)
