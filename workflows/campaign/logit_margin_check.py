#!/usr/bin/env python
"""Was the eq:gcorr pool drawn from the margin the fit actually uses?

``make_pool`` draws the emulator's training pool through ``apply_margins``, and
raises if a logit-margin parameter leaves (0, 1). ``make_gcorr_pool.draw_pool``
exponentiates a Gaussian and does neither.

``apply_margins`` states the cost of that: "A pool drawn from a different margin
than the fit evaluates the surrogate off the manifold it learned, with no
symptom, because every number stays plausible."

Checks three things. Whether the gcorr pool holds theta the fit cannot produce.
Whether the logit parameters' spread stops responding to omega, which is where a
negative ``d log IQR / d log omega`` would come from. And whether disabling the
margin flips that derivative's sign, which would name it as the cause.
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
    ap.add_argument("--train-dir", type=Path, default=None,
                    help="the eq:gcorr pool, to check its theta against the bound")
    ap.add_argument("--n-cloud", type=int, default=20000)
    ap.add_argument("--eps", type=float, default=0.1)
    args = ap.parse_args()

    sys.path.insert(0, str(args.root))
    sys.path.insert(0, str(args.root / "workflows"))
    import jax

    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp
    import pandas as pd
    import vpop_fit
    from vpop_fit import build_mechanism

    from qsp_inference.vpop.predict import patient_cloud, readout_cloud

    mech, parts = build_mechanism(args.root, args.emulator_dir,
                                  n_cloud=args.n_cloud)
    names = list(parts["param_names"])
    logit = mech.logit
    if logit is None:
        print("this problem declares no logit margins; nothing to check")
        return
    mask = np.asarray(logit, dtype=bool)
    lg = [n for n, m in zip(names, mask) if m]
    print(f"{len(lg)} of {len(names)} parameters carry a logit margin: {lg}")

    mu_0, omega_0, _ = vpop_fit.plug_in(parts)
    mu_0 = jnp.asarray(mu_0)
    omega_0 = np.asarray(omega_0, dtype=float)
    log_R = jnp.asarray(parts["log_R_0"]) if len(parts["aux_order"]) else None
    beta = jnp.zeros(0)

    if args.train_dir:
        df = pd.read_parquet(
            next(args.train_dir.glob("train_*.parquet"))).set_index("sample_index")
        th = df[[f"param:{n}" for n in names]].to_numpy(dtype=float)
        print(f"\ngcorr pool, {len(th)} rows: theta at or above 1 where the fit "
              f"bounds it below 1")
        for n, j in zip(lg, np.flatnonzero(mask)):
            col = th[:, j]
            print(f"  {n:<32} {(col >= 1.0).mean():>7.1%} over bound   "
                  f"max {col.max():>10.3g}   median {np.median(col):>8.3f}")

    print(f"\nthe fit's cloud: does each logit parameter's spread follow omega?")
    print(f"{'parameter':<32}{'sd 0.9w':>10}{'sd 1.0w':>10}{'sd 1.1w':>10}"
          f"{'ratio':>9}{'frac >.99':>11}")
    for n, j in zip(lg, np.flatnonzero(mask)):
        sds = []
        for s in (1.0 - args.eps, 1.0, 1.0 + args.eps):
            vt = np.asarray(patient_cloud(mu_0, jnp.asarray(omega_0 * s), mech),
                            dtype=float)
            sds.append(vt[:, j].std())
            if s == 1.0:
                frac = float((np.exp(vt[:, j]) > 0.99).mean())
        print(f"{n:<32}{sds[0]:>10.4f}{sds[1]:>10.4f}{sds[2]:>10.4f}"
              f"{sds[2] / sds[0]:>9.3f}{frac:>11.1%}")
    print("  ratio 1.222 is a spread that tracks omega; below it the margin is "
          "saturating.")

    def derivative(tag):
        out = {}
        for s in (1.0 - args.eps, 1.0 + args.eps):
            out[s] = np.asarray(
                readout_cloud(mu_0, jnp.asarray(omega_0 * s), beta, mech,
                              log_R=log_R), dtype=float)
        base = np.asarray(readout_cloud(mu_0, jnp.asarray(omega_0), beta, mech,
                                        log_R=log_R), dtype=float)
        keep = (np.isfinite(base) & np.isfinite(out[1.0 - args.eps])
                & np.isfinite(out[1.0 + args.eps]))
        d, iq0 = [], []
        for j in range(base.shape[1]):
            m = keep[:, j]
            if m.sum() < 200:
                continue
            def q(x):
                return np.percentile(x[m, j], 75) - np.percentile(x[m, j], 25)
            hi, lo, b = q(out[1.0 + args.eps]), q(out[1.0 - args.eps]), q(base)
            iq0.append(b)
            if hi > 0 and lo > 0:
                d.append((np.log(hi) - np.log(lo))
                         / (np.log(1.0 + args.eps) - np.log(1.0 - args.eps)))
        d = np.array(d)
        print(f"  {tag:<22} median s {np.median(d):>8.3f}   "
              f"positive {int((d > 0).sum())}/{len(d)}   "
              f"median IQR at phi_0 {np.median(iq0):>7.3f}")

    print(f"\nd log IQR / d log omega, and the cloud's own width")
    derivative("with logit margin")
    object.__setattr__(mech, "logit", None)
    derivative("lognormal throughout")


if __name__ == "__main__":
    main()
