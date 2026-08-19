"""Every readout's channel, its rows' comparison scale, and where its values land.

Checks on the real corpus what the unit tests check on a toy: the channel is
logit exactly for LOGIT_KINDS, a fraction readout's natural-unit cloud is inside
(0, 1), and eq:disc at a realistic kappa keeps it there.
"""
import numpy as np

import probe


def check(p):
    import jax.numpy as jnp
    from qsp_inference.vpop.predict import (apply_map, cohort_columns,
                                            natural_cloud, readout_cloud,
                                            reference_levels)
    from qsp_inference.vpop.rows import LOGIT_KINDS

    targets, ro = p.parts["targets"], list(p.parts["readouts"])
    mask = np.asarray(p.mech.logit_readout)
    kind_of = {r: ((targets[r].get("observable") or {}).get("readout") or {})
               .get("quantity_kind") for r in ro}

    print("=== channel against declared kind ===")
    bad = [r for r in ro if (kind_of[r] in LOGIT_KINDS) != bool(mask[ro.index(r)])]
    print("  %d readouts, %d on a logit channel, %d disagreeing with their kind"
          % (len(ro), int(mask.sum()), len(bad)))
    if bad:
        for r in bad:
            print("    MISMATCH %-46s kind=%s channel=%s"
                  % (r[:46], kind_of[r], "logit" if mask[ro.index(r)] else "log"))

    mu0 = jnp.asarray(p.prior.mu_0)
    om0 = jnp.asarray(p.prior.omega_0)
    lr0 = jnp.asarray(p.prior.log_R_0)
    x = readout_cloud(mu0, om0, jnp.zeros(len(p.mech.beta_species)), p.mech, lr0)
    nat = np.asarray(natural_cloud(x, p.mech))
    xs = np.asarray(x)

    print("\n=== the logit-channel readouts, in natural units ===")
    print("  %-46s %6s %9s %9s %9s" % ("readout", "kind", "min", "median", "max"))
    for j in np.flatnonzero(mask):
        v = nat[:, j]
        flag = "" if (v > 0).all() and (v < 1).all() else "   OUT OF (0,1)"
        print("  %-46s %6s %9.5f %9.5f %9.5f%s"
              % (ro[j][:46], (kind_of[ro[j]] or "?")[:6], v.min(),
                 np.median(v), v.max(), flag))

    print("\n=== the log-channel readouts stay positive ===")
    lo = nat[:, ~mask]
    print("  %d readouts, min %.4g, non-finite %d"
          % (lo.shape[1], lo.min(), int((~np.isfinite(lo)).sum())))

    # eq:disc at the kappa that broke the log channel, applied to every logit
    # column at once. c is the plug-in pivot, exactly as the fit uses it.
    refs = np.asarray(reference_levels(mu0, om0, p.mech, log_R_0=lr0))
    print("\n=== eq:disc on the logit channel, log kappa 0.615 and 4.0 ===")
    for lk in (0.615, 2.0, 4.0):
        idx = np.flatnonzero(mask)
        Zb = np.ones((len(idx), 1))
        mapped = apply_map(jnp.asarray(xs[:, idx]), jnp.zeros(1),
                           jnp.array([lk]), jnp.asarray(refs[idx]),
                           jnp.zeros((len(idx), 1)), jnp.asarray(Zb))
        f = np.asarray(natural_cloud(mapped, p.mech, cols=tuple(idx)))
        print("  log kappa %4.2f  frac in [%.6f, %.6f]  above 1: %d  non-finite %d"
              % (lk, f.min(), f.max(), int((f > 1.0).sum()),
                 int((~np.isfinite(f)).sum())))

    # And what the rows themselves now report, against what they did.
    specs = [s for plan in p.problem.plans for cid in plan.cohort_ids
             for s in p.problem.specs_by_cohort[cid]]
    y = np.concatenate([np.asarray(v) for v in p.observed])
    tau = np.asarray(p.tau(mu0, om0))
    sd = np.asarray(p.sd)
    z = (y - tau) / sd
    print("\n=== rows at the prior, worst |z| ===")
    print("  %-44s %-9s %6s %9s %9s %8s" % ("target", "stat", "scale", "y",
                                            "tau", "z"))
    for i in np.argsort(-np.abs(z))[:12]:
        print("  %-44s %-9s %6s %9.4f %9.4f %8.2f"
              % (specs[i].target_id[:44], specs[i].stat, specs[i].scale,
                 y[i], tau[i], z[i]))
    print("  median |z| %.2f, |z|>4 in %d of %d, non-finite tau %d"
          % (np.median(np.abs(z)), int((np.abs(z) > 4).sum()), len(z),
             int((~np.isfinite(tau)).sum())))


if __name__ == "__main__":
    probe.smoke(check)
