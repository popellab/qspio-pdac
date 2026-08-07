#!/usr/bin/env python
"""``d log IQR_r / d log omega``: what an emulator's IQR shortfall costs omega.

Every translation from "the predicted cohort is x% too narrow" to "omega comes
out y% too large" has assumed this derivative is 1. It need not be: these
readouts are fractions and ratios, several of them saturating, and where the
derivative is below 1 the omega bias is LARGER than the shortfall, by the
reciprocal.

The fit solves ``IQR_pred(omega_hat) = IQR_obs``. With the surrogate narrow by a
factor ``1 - delta``, that puts ``log(omega_hat / omega_0) = -log(1 - delta) / s``,
so ``s`` is the whole conversion and 1/s is the multiplier on every bias figure
quoted so far.

Scales the whole omega vector at once, since that is the direction a uniform
shortfall pushes. A per-parameter elasticity is a different question and a much
larger one.

No new simulation: this is the emulator's own cloud at two nearby omegas, and
eq:crn's z is frozen, so the two clouds are the same patients and the difference
is the width alone.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--emulator-dir", type=Path, required=True)
    ap.add_argument("--gcorr-dir", type=Path, default=None,
                    help="apply eq:gcorr; the derivative is a property of the "
                         "map, so the corrected surrogate estimates it better")
    ap.add_argument("--n-cloud", type=int, default=20000)
    ap.add_argument("--eps", type=float, default=0.1,
                    help="fractional step on omega, central difference in log")
    ap.add_argument("--eps2", type=float, default=0.05,
                    help="second step, to see whether s is stable")
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args()

    sys.path.insert(0, str(args.root))
    sys.path.insert(0, str(args.root / "workflows"))
    import jax

    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp
    import vpop_fit
    from vpop_fit import build_mechanism

    from qsp_inference.vpop.predict import readout_cloud

    mech, parts = build_mechanism(args.root, args.emulator_dir,
                                  n_cloud=args.n_cloud)
    if args.gcorr_dir:
        # Rebuilt rather than patched: g_fn closes over the arm dicts, so
        # attaching a correction after the fact would leave the closure reading
        # the uncorrected ones.
        from qsp_inference.vpop.assemble import scenario_table  # noqa: F401
        from qsp_inference.vpop.emulator import (build_extra_fn, build_g_fn,
                                                 load_arm)
        from vpop_fit import reorder_arm

        arms = {a: reorder_arm(
            load_arm(args.emulator_dir / f"emulator_{a}.pt",
                     gcorr=args.gcorr_dir / f"gcorr_{a}.npz"),
            parts["param_names"]) for a in parts["table"].arms()}
        table = parts["table"]
        object.__setattr__(mech, "g_fn",
                           build_g_fn(arms, table.scenarios, parts["species"]))
        if mech.extra_at:
            object.__setattr__(mech, "extra_fn", build_extra_fn(
                arms, table.scenarios, mech.extra_at))
        print(f"eq:gcorr applied from {args.gcorr_dir}")

    mu_0, omega_0, _ = vpop_fit.plug_in(parts)
    mu_0 = jnp.asarray(mu_0)
    omega_0 = np.asarray(omega_0, dtype=float)
    log_R = jnp.asarray(parts["log_R_0"]) if len(parts["aux_order"]) else None
    beta = jnp.zeros(0)
    ro = list(mech.readouts)

    def cloud_at(scale):
        return np.asarray(readout_cloud(mu_0, jnp.asarray(omega_0 * scale), beta,
                                        mech, log_R=log_R), dtype=float)

    def iqr_on(x, mask):
        """IQR per readout over ``mask``, which is COMMON across the scales.

        A per-scale mask is what makes this measurement wrong. h_r takes logs of
        ratios, so a patient whose species reaches zero goes non-finite, and
        those are the extreme patients. Masking per scale therefore drops more of
        the tail at wider omega and reports a narrower cloud for a wider
        population -- every readout comes back with a negative derivative. z is
        frozen, so patient i is the same patient at every scale and the masks can
        simply be intersected.
        """
        out = np.full(x.shape[1], np.nan)
        for j in range(x.shape[1]):
            if mask[:, j].sum() < 200:
                continue
            col = x[mask[:, j], j]
            out[j] = np.percentile(col, 75) - np.percentile(col, 25)
        return out

    # Where a negative derivative would come from, if there is one: the cloud in
    # log theta, the species the emulator emits, or h_r's composition of them.
    # Each is measured, because a sign that appears at one of the three is a
    # different finding from a sign that appears at another.
    from qsp_inference.vpop.predict import patient_cloud

    print(f"{'scale':>8}{'sd log theta':>15}{'sd log species':>17}{'IQR readout':>14}")
    for scale in (1.0 - args.eps, 1.0, 1.0 + args.eps):
        vt = np.asarray(patient_cloud(mu_0, jnp.asarray(omega_0 * scale), mech),
                        dtype=float)
        sp = np.concatenate([
            np.log(np.maximum(np.asarray(mech.g_fn(jnp.asarray(vt), k),
                                         dtype=float), 1e-300))
            for k in range(mech.n_scenarios)], axis=1)
        rr = cloud_at(scale)
        print(f"{scale:>8.2f}{np.median(vt.std(0)):>15.4f}"
              f"{np.median(sp.std(0)):>17.4f}"
              f"{np.nanmedian(np.nanpercentile(rr, 75, axis=0) - np.nanpercentile(rr, 25, axis=0)):>14.4f}")

    base = cloud_at(1.0)
    print(f"\nfinite fraction of the cloud, per scale on omega")
    print(f"{'scale':>8}{'median over readouts':>24}{'min':>9}")
    fin = {}
    for scale in (1.0 - args.eps, 1.0 - args.eps2, 1.0,
                  1.0 + args.eps2, 1.0 + args.eps):
        x = base if scale == 1.0 else cloud_at(scale)
        f = np.isfinite(x)
        fin[round(scale, 6)] = (x, f)
        print(f"{scale:>8.2f}{f.mean(0).mean():>24.3%}{f.mean(0).min():>9.1%}")
    print("A fraction that falls as omega grows is not only a measurement "
          "problem: the\nfit computes its cohort statistics on whoever is left.")

    rows = {}
    for eps in (args.eps, args.eps2):
        xh, fh = fin[round(1.0 + eps, 6)]
        xl, fl = fin[round(1.0 - eps, 6)]
        common = fh & fl & fin[1.0][1]
        hi, lo = iqr_on(xh, common), iqr_on(xl, common)
        with np.errstate(divide="ignore", invalid="ignore"):
            s = ((np.log(hi) - np.log(lo))
                 / (np.log(1.0 + eps) - np.log(1.0 - eps)))
        s = np.where((hi > 0) & (lo > 0), s, np.nan)
        rows[eps] = s
        ok = np.isfinite(s)
        print(f"\neps {eps:g}: {int(ok.sum())} of {len(ro)} readouts scored on "
              f"{int(common.all(1).sum())} patients finite at every scale")
        print(f"  d log IQR / d log omega   median {np.nanmedian(s):.3f}   "
              f"p10 {np.nanpercentile(s, 10):.3f}   p90 {np.nanpercentile(s, 90):.3f}")

    s = rows[args.eps]
    both = np.isfinite(s) & np.isfinite(rows[args.eps2])
    print(f"\nstability across the two steps: max |difference| "
          f"{np.nanmax(np.abs(s[both] - rows[args.eps2][both])):.3f}")

    med = float(np.nanmedian(s))
    print(f"\nwhat this does to the quoted bias, at the median s = {med:.3f}")
    print(f"{'IQR shortfall':>16}{'omega bias at s=1':>20}{'omega bias at this s':>23}")
    for delta in (0.079, 0.063, 0.035):
        naive = 1.0 / (1.0 - delta) - 1.0
        real = np.exp(-np.log(1.0 - delta) / med) - 1.0 if med > 0 else np.nan
        print(f"{delta:>15.1%}{naive:>19.1%}{real:>22.1%}")

    # Per readout, since a median hides the saturating ones and those are where
    # the assumption was suspected to fail.
    order = np.argsort(np.where(np.isfinite(s), s, np.inf))
    print(f"\nleast sensitive readouts (smallest s, largest omega penalty)")
    print(f"{'readout':<48}{'s':>8}{'1/s':>8}")
    for j in order[:10]:
        if np.isfinite(s[j]):
            print(f"{ro[j][:46]:<48}{s[j]:>8.3f}{1.0 / s[j]:>8.2f}")

    if args.out:
        args.out.write_text(json.dumps(
            {"readouts": ro, "eps": args.eps, "eps2": args.eps2,
             "n_cloud": args.n_cloud, "gcorr": str(args.gcorr_dir or ""),
             "s": [None if not np.isfinite(v) else float(v) for v in s],
             "s_eps2": [None if not np.isfinite(v) else float(v)
                        for v in rows[args.eps2]]}, indent=2))
        print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
