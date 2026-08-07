#!/usr/bin/env python
"""Does the fit's cloud consist of patients the simulator would refuse?

``train_emulator`` fits the species head on ``status == 0`` rows only, and says
so: dropping the rest "threw away three quarters of the campaign". It fits a
second head to predict that status, and closes with "what the fit does with the
status head is not settled here."

Nothing does anything with it. ``readout_cloud`` pushes every drawn patient
through ``g_fn``, so wherever the refused region has mass, the cloud is carrying
species the net was never shown a single example of.

Measures three things at a few omegas: how much of the cloud the status head
calls admissible, what the refused patients do to the species spread and the
readout IQR, and what ``d log IQR / d log omega`` becomes on the patients that
are admissible at every scale.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--emulator-dir", type=Path, required=True)
    ap.add_argument("--gcorr-dir", type=Path, default=None)
    ap.add_argument("--n-cloud", type=int, default=20000)
    ap.add_argument("--eps", type=float, default=0.1)
    ap.add_argument("--p-admit", type=float, default=0.5,
                    help="every arm must give the patient at least this "
                         "probability of solving")
    args = ap.parse_args()

    sys.path.insert(0, str(args.root))
    sys.path.insert(0, str(args.root / "workflows"))
    import jax

    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp
    import vpop_fit
    from vpop_fit import build_mechanism, reorder_arm

    from qsp_inference.vpop.emulator import (arm_status_logprob, build_extra_fn,
                                             build_g_fn, load_arm)
    from qsp_inference.vpop.predict import patient_cloud, readout_cloud

    mech, parts = build_mechanism(args.root, args.emulator_dir,
                                  n_cloud=args.n_cloud)
    arm_names = list(parts["table"].arms())
    arms = {a: reorder_arm(
        load_arm(args.emulator_dir / f"emulator_{a}.pt",
                 gcorr=(args.gcorr_dir / f"gcorr_{a}.npz") if args.gcorr_dir
                 else None),
        parts["param_names"]) for a in arm_names}
    if args.gcorr_dir:
        # g_fn closes over its own arm dicts, so the correction has to be rebuilt
        # into the closure rather than attached to these.
        table = parts["table"]
        object.__setattr__(mech, "g_fn",
                           build_g_fn(arms, table.scenarios, parts["species"]))
        if mech.extra_at:
            object.__setattr__(mech, "extra_fn",
                               build_extra_fn(arms, table.scenarios, mech.extra_at))
        print(f"eq:gcorr applied from {args.gcorr_dir}")

    mu_0, omega_0, _ = vpop_fit.plug_in(parts)
    mu_0 = jnp.asarray(mu_0)
    omega_0 = np.asarray(omega_0, dtype=float)
    log_R = jnp.asarray(parts["log_R_0"]) if len(parts["aux_order"]) else None
    beta = jnp.zeros(0)

    print(f"status codes per arm: "
          f"{ {a: arms[a]['status_codes'] for a in arm_names} }")

    def at(scale):
        om = jnp.asarray(omega_0 * scale)
        vt = patient_cloud(mu_0, om, mech)
        p_ok = np.stack([
            np.exp(np.asarray(arm_status_logprob(arms[a], vt, code=0),
                              dtype=float)) for a in arm_names])
        sp = np.concatenate([
            np.log(np.maximum(np.asarray(mech.g_fn(vt, k), dtype=float), 1e-300))
            for k in range(mech.n_scenarios)], axis=1)
        x = np.asarray(readout_cloud(mu_0, om, beta, mech, log_R=log_R),
                       dtype=float)
        return p_ok, sp, x

    def iqr(x, rows):
        out = np.full(x.shape[1], np.nan)
        for j in range(x.shape[1]):
            col = x[rows, j]
            col = col[np.isfinite(col)]
            if len(col) >= 200:
                out[j] = np.percentile(col, 75) - np.percentile(col, 25)
        return out

    scales = (1.0 - args.eps, 1.0, 1.0 + args.eps)
    got = {}
    print(f"\n{'scale':>7}{'admissible':>12}{'per-arm min':>13}"
          f"{'sd log sp all':>15}{'admitted':>10}"
          f"{'IQR all':>10}{'admitted':>10}")
    for s in scales:
        p_ok, sp, x = at(s)
        adm = (p_ok >= args.p_admit).all(axis=0)
        got[round(s, 6)] = (adm, sp, x)
        allrows = np.ones(len(adm), bool)
        print(f"{s:>7.2f}{adm.mean():>12.1%}"
              f"{p_ok.mean(axis=1).min():>13.1%}"
              f"{np.median(sp.std(0)):>15.3f}"
              f"{np.median(sp[adm].std(0)):>10.3f}"
              f"{np.nanmedian(iqr(x, allrows)):>10.3f}"
              f"{np.nanmedian(iqr(x, adm)):>10.3f}")

    # The species the net never had an example of, against the ones it did.
    adm, sp, x = got[1.0]
    print(f"\nat phi_0, log species: admitted sd {np.median(sp[adm].std(0)):.3f}, "
          f"refused sd {np.median(sp[~adm].std(0)):.3f}")
    print(f"  refused median |log species - admitted median|: "
          f"{np.median(np.abs(np.median(sp[~adm], 0) - np.median(sp[adm], 0))):.3f}")

    # s on a fixed set: admissible at every scale, so the population whose
    # composition cannot change underneath the difference.
    common = got[round(scales[0], 6)][0] & adm & got[round(scales[2], 6)][0]
    print(f"\n{int(common.sum())} of {len(adm)} patients admissible at every scale")
    hi = iqr(got[round(scales[2], 6)][2], common)
    lo = iqr(got[round(scales[0], 6)][2], common)
    with np.errstate(divide="ignore", invalid="ignore"):
        d = ((np.log(hi) - np.log(lo))
             / (np.log(1.0 + args.eps) - np.log(1.0 - args.eps)))
    d = np.where((hi > 0) & (lo > 0), d, np.nan)
    print(f"d log IQR / d log omega on that set   median {np.nanmedian(d):.3f}   "
          f"p10 {np.nanpercentile(d, 10):.3f}   p90 {np.nanpercentile(d, 90):.3f}")
    print(f"  readouts with a positive derivative: "
          f"{int(np.nansum(d > 0))} of {int(np.isfinite(d).sum())}")
    print(f"  median IQR at phi_0 on that set: "
          f"{np.nanmedian(iqr(x, common)):.3f} log units")


if __name__ == "__main__":
    main()
