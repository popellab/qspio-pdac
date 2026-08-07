#!/usr/bin/env python
"""Readout spread against distance from the training centre, in 271 dimensions.

Widening the between-patient draw by 1.5 takes the median readout IQR from 9.4
log units to 2.3, and the epistemic draw at the fit's own width gives 14.8 while
the same draw at full width gives 2.7. Narrow is wild and wide is sane, for both
correlations, which no smooth map does as a function of width alone.

What it is a function of is radius. A Gaussian in P dimensions puts almost all of
its mass on a shell at ``sqrt(P)`` standardised units, with a spread of about
``1/sqrt(2)`` regardless of P. So a cloud can match the training pool's centre on
every parameter, sit inside its range on every parameter, and still occupy a
region the pool never visited, because the interior of a high-dimensional
Gaussian is empty.

Sweeps the width and reports both, so the readout spread can be read against the
shell the emulator was actually fitted on.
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
                    help="the emulator's own training pool, for the shell")
    ap.add_argument("--gcorr-dir", type=Path, default=None,
                    help="eq:gcorr coefficients to apply")
    ap.add_argument("--gcorr-pool", type=Path, default=None,
                    help="the eq:gcorr pool, for its shell")
    ap.add_argument("--n-cloud", type=int, default=8192)
    args = ap.parse_args()

    sys.path.insert(0, str(args.root))
    sys.path.insert(0, str(args.root / "workflows"))
    import jax

    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp
    import pandas as pd
    import vpop_fit
    from vpop_fit import build_mechanism, reorder_arm

    from qsp_inference.vpop.emulator import build_extra_fn, build_g_fn, load_arm

    mech, parts = build_mechanism(args.root, args.emulator_dir,
                                  n_cloud=args.n_cloud)
    names = list(parts["param_names"])
    mu_0, omega_0, _ = vpop_fit.plug_in(parts)
    mu_0 = np.asarray(mu_0, dtype=float)
    omega_0 = np.asarray(omega_0, dtype=float)
    log_R = jnp.asarray(parts["log_R_0"]) if len(parts["aux_order"]) else None
    arm_names = list(parts["table"].arms())
    arms = {a: reorder_arm(
        load_arm(args.emulator_dir / f"emulator_{a}.pt",
                 gcorr=(args.gcorr_dir / f"gcorr_{a}.npz") if args.gcorr_dir
                 else None), names) for a in arm_names}
    if args.gcorr_dir:
        table = parts["table"]
        object.__setattr__(mech, "g_fn",
                           build_g_fn(arms, table.scenarios, parts["species"]))
        if mech.extra_at:
            object.__setattr__(mech, "extra_fn",
                               build_extra_fn(arms, table.scenarios, mech.extra_at))

    x_mu = np.asarray(arms[arm_names[0]]["x_mu"], dtype=float)
    x_sd = np.asarray(arms[arm_names[0]]["x_sd"], dtype=float)
    P = len(names)
    print(f"P {P}   sqrt(P) {np.sqrt(P):.2f}   shell spread ~{1/np.sqrt(2):.2f}")

    def radius(lt):
        z = (np.asarray(lt, dtype=float) - x_mu[None, :]) / np.maximum(x_sd, 1e-12)
        return np.sqrt((z ** 2).sum(1))

    if args.train_dir:
        for tag, d in (("emulator training pool", args.train_dir),
                       ("eq:gcorr pool", args.gcorr_pool)):
            if d is None:
                continue
            g = sorted(Path(d).glob("train_*.parquet"))
            if not g:
                continue
            df = pd.read_parquet(g[0]).set_index("sample_index")
            r = radius(np.log(df[[f"param:{n}" for n in names]].to_numpy(float)))
            print(f"{tag:<26} n {len(r):>6}  radius median {np.median(r):>7.2f}  "
                  f"p10 {np.percentile(r, 10):>6.2f}  p90 {np.percentile(r, 90):>6.2f}")

    def med_iqr(lt):
        y = jnp.stack([mech.g_fn(lt, s) for s in range(mech.n_scenarios)])
        if mech.extra_fn is None or not mech.extra_at:
            x = np.asarray(mech.h_fn(y, log_R), dtype=float)
        else:
            x = np.asarray(mech.h_fn(y, log_R, {
                (s, n): mech.extra_fn(lt, s, n)
                for s, n in mech.extra_at}), dtype=float)
        v = []
        for j in range(x.shape[1]):
            c = x[np.isfinite(x[:, j]), j]
            if len(c) >= 200:
                v.append(np.percentile(c, 75) - np.percentile(c, 25))
        sp = np.concatenate([
            np.log(np.maximum(np.asarray(mech.g_fn(lt, s), dtype=float), 1e-300))
            for s in range(mech.n_scenarios)], axis=1)
        return float(np.median(v)), float(np.median(sp.std(0)))

    zL = np.asarray(mech.zL)
    print(f"\n{'omega scale':>12}{'sd log theta':>14}{'radius':>9}"
          f"{'sd log species':>16}{'median IQR':>12}")
    for s in (0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5):
        lt = jnp.asarray(mu_0[None, :] + s * omega_0[None, :] * zL)
        iq, sp = med_iqr(lt)
        print(f"{s:>12.2f}{np.median(np.asarray(lt, float).std(0)):>14.4f}"
              f"{np.median(radius(lt)):>9.2f}{sp:>16.3f}{iq:>12.3f}")
    print("\nThe fit runs at scale 1.00. Read its radius against the pool rows "
          "above.")


if __name__ == "__main__":
    main()
