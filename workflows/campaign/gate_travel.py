"""How far the eq:elig weights travel, and what freezing them would cost.

The gate inside the log density collapses the step size by 60x to 90x, so
holding the weights at a reference is the obvious escape. It only works if the
weights barely move. The number that decides it is not the weights but what they
do to the rows: tau at a fitted point with frozen weights against tau there with
live ones, in each row's own sd, with no weighting shown alongside as the
reference point.

    python gate_travel.py --gate gates/gate_08d_full.npz --fit fixs_08e/c1

Paths are relative to VPOP_DIR, or absolute.
"""
import argparse
from pathlib import Path

import numpy as np

import probe


def posterior_mean(fit_dir: Path):
    ps = sorted(fit_dir.glob("chain_*.npz"))
    if not ps:
        raise SystemExit("no chains in %s" % fit_dir)
    cs = [np.load(p, allow_pickle=True) for p in ps]
    out = {k: np.concatenate([np.asarray(c[k], float) for c in cs],
                             axis=0).mean(axis=0)
           for k in ("mu", "omega")}
    return out["mu"], out["omega"], len(ps)


def travel(p, fit_dir: Path):
    import jax.numpy as jnp
    from qsp_inference.vpop.predict import (patient_cloud, readout_cloud,
                                            tau_from_readouts)

    mech = p.mech
    if mech.w_fn is None:
        raise SystemExit("built without eligibility; pass --gate")

    mu0, om0 = jnp.asarray(p.prior.mu_0), jnp.asarray(p.prior.omega_0)
    mu1, om1, n_ch = posterior_mean(fit_dir)
    mu1, om1 = jnp.asarray(mu1), jnp.asarray(om1)
    print("fitted point: %s over %d chains" % (fit_dir.name, n_ch))

    w0 = np.asarray(mech.w_fn(patient_cloud(mu0, om0, mech)))
    w1 = np.asarray(mech.w_fn(patient_cloud(mu1, om1, mech)))
    print("\n=== the weights, paired by CRN draw ===")
    for lbl, w in (("prior", w0), ("fitted", w1)):
        print("  %-7s mean %.4f  p05 %.4f p50 %.4f p95 %.4f  ESS/N %.4f"
              % (lbl, w.mean(), *np.percentile(w, [5, 50, 95]),
                 w.sum() ** 2 / (len(w) * (w ** 2).sum())))
    print("  |w1-w0|: median %.4f p95 %.4f   corr %.4f"
          % (np.median(np.abs(w1 - w0)), np.percentile(np.abs(w1 - w0), 95),
             np.corrcoef(w0, w1)[0, 1]))

    def tau_with(mu, om, w):
        x = readout_cloud(mu, om, jnp.zeros(len(mech.beta_species)), mech,
                          jnp.asarray(p.prior.log_R_0))
        return np.asarray(jnp.concatenate(tau_from_readouts(
            x, jnp.zeros(p.prior.dim_a), jnp.zeros(p.prior.dim_b),
            p.problem.plans, p.problem.specs_by_cohort, p.problem.refs, mech,
            w=w, designs=p.problem.designs, mass_table=p.problem.mass_table)))

    live = tau_with(mu1, om1, jnp.asarray(w1))
    sd = np.asarray(p.sd)
    print("\n=== at the fitted point, against live weights ===")
    for lbl, t in (("frozen at the prior", tau_with(mu1, om1, jnp.asarray(w0))),
                   ("no weighting", tau_with(mu1, om1, None))):
        d = np.abs(t - live) / sd
        print("  %-20s |dtau|/sd  median %.4f p90 %.4f max %.4f  (>0.25 in %d/%d)"
              % (lbl, np.median(d), np.percentile(d, 90), d.max(),
                 int((d > 0.25).sum()), len(d)))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--gate", type=Path, required=True)
    ap.add_argument("--fit", type=Path, required=True)
    a = ap.parse_args()
    gate = a.gate if a.gate.is_absolute() else probe.VPOP / a.gate
    fit = a.fit if a.fit.is_absolute() else probe.VPOP / a.fit
    probe.smoke(travel, fit, eligibility=True, gate=gate)
