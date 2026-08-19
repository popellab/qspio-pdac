"""eq:disc, split into its offset and its spread, per row.

``disc`` in corpus_audit is the total of a and b together. They are different
claims with different fixes: a is an additive assay offset on the readout, b
rescales the per-patient cloud BEFORE the statistic, so on a tail quantile it
moves the location too. Which one moves a row decides whether the discrepancy
needs more columns or fewer.
"""
import argparse
from pathlib import Path

import numpy as np

import probe

SITES = ("mu", "omega", "a", "b", "log_R")


def split(p, fit_dir: Path):
    import jax.numpy as jnp

    cs = [np.load(q, allow_pickle=True) for q in sorted(fit_dir.glob("chain_*.npz"))]
    pt = {k: np.concatenate([np.asarray(c[k], float) for c in cs],
                            axis=0).mean(axis=0) for k in SITES}
    mu, om = jnp.asarray(pt["mu"]), jnp.asarray(pt["omega"])
    lr = jnp.asarray(pt["log_R"])
    a, b = jnp.asarray(pt["a"]), jnp.asarray(pt["b"])
    z0 = jnp.zeros_like(a)

    specs = [s for plan in p.problem.plans for cid in plan.cohort_ids
             for s in p.problem.specs_by_cohort[cid]]
    y = np.concatenate([np.asarray(v) for v in p.observed])
    sd = np.asarray(p.sd)

    t_bare = np.asarray(p.tau(mu, om, log_R=lr))
    t_a = np.asarray(p.tau(mu, om, a=a, b=z0, log_R=lr))
    t_b = np.asarray(p.tau(mu, om, a=z0, b=b, log_R=lr))
    t_ab = np.asarray(p.tau(mu, om, a=a, b=b, log_R=lr))

    da, db, dab = (t_a - t_bare) / sd, (t_b - t_bare) / sd, (t_ab - t_bare) / sd
    zb, zf = (y - t_bare) / sd, (y - t_ab) / sd

    print("=== %s, %d chains ===" % (fit_dir.name, len(cs)))
    print("\n%-40s %-9s %7s %7s %7s %7s %7s"
          % ("target", "stat", "z bare", "z fit", "a only", "b only", "both"))
    order = np.argsort(-np.abs(dab))
    for i in order[:22]:
        print("%-40s %-9s %7.2f %7.2f %7.2f %7.2f %7.2f"
              % (specs[i].target_id[:40], specs[i].stat, zb[i], zf[i],
                 da[i], db[i], dab[i]))

    print("\n=== the fold-change rows ===")
    print("%-40s %-9s %7s %7s %7s %7s %7s"
          % ("target", "stat", "z bare", "z fit", "a only", "b only", "both"))
    for i in range(len(specs)):
        if "_fc_" in specs[i].target_id:
            print("%-40s %-9s %7.2f %7.2f %7.2f %7.2f %7.2f"
                  % (specs[i].target_id[:40], specs[i].stat, zb[i], zf[i],
                     da[i], db[i], dab[i]))

    print("\n=== corpus-wide, which term moves rows ===")
    for lbl, d in (("a only", da), ("b only", db), ("both", dab)):
        print("  %-8s median |move| %6.2f sd   p90 %6.2f   >1 sd in %3d of %d"
              % (lbl, np.median(np.abs(d)), np.percentile(np.abs(d), 90),
                 int((np.abs(d) > 1).sum()), len(d)))
    print("\n  median |z|  bare %.2f   with eq:disc %.2f"
          % (np.median(np.abs(zb)), np.median(np.abs(zf))))
    better = int((np.abs(zf) < np.abs(zb)).sum())
    print("  eq:disc improves %d rows, worsens %d" % (better, len(zb) - better))
    print("  rows the bare model fits (|z|<2) that eq:disc pushes past 4: %d"
          % int(((np.abs(zb) < 2) & (np.abs(zf) > 4)).sum()))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("fit", type=Path)
    a = ap.parse_args()
    fit = a.fit if a.fit.is_absolute() else probe.VPOP / a.fit
    probe.smoke(split, fit)
