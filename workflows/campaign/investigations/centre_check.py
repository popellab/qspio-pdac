#!/usr/bin/env python
"""Is the fit reading the emulator where the emulator was trained?

A wider theta cloud cannot produce a narrower readout spread through the same
map, and that is what the pool and the fit's cloud report: the eq:gcorr pool has
sd log theta 0.88 and readout IQR 2.7, the fit's cloud at phi_0 has 0.35 and
10.4, through the same nets. Two clouds of different width can only invert like
that if they sit in different places.

``arm["x_mu"]`` and ``arm["x_sd"]`` are the training pool's own mean and spread
in log theta, stored by ``train_emulator`` to standardise its input. So the
question needs no pool on disk: measure ``(mu_0 - x_mu) / x_sd`` and read off how
many training standard deviations the fit's evaluation centre sits from the
centre of the data the net was fitted to.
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
    ap.add_argument("--n-cloud", type=int, default=20000)
    args = ap.parse_args()

    # This file's own workflows/, not the corpus's. --root is a project root,
    # which for any corpus but this one holds no vpop_fit to import.
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    import jax

    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp
    import vpop_fit
    from vpop_fit import build_mechanism, reorder_arm

    from qsp_inference.vpop.mechanism import load_arm
    from qsp_inference.vpop.predict import patient_cloud

    mech, parts = build_mechanism(args.root, args.emulator_dir,
                                  n_cloud=args.n_cloud)
    names = list(parts["param_names"])
    mu_0, omega_0, _ = vpop_fit.plug_in(parts)
    mu_0 = np.asarray(mu_0, dtype=float)
    omega_0 = np.asarray(omega_0, dtype=float)

    arm_names = list(parts["table"].arms())
    arm = reorder_arm(load_arm(args.emulator_dir / f"emulator_{arm_names[0]}.pt"),
                      names)
    x_mu = np.asarray(arm["x_mu"], dtype=float)
    x_sd = np.asarray(arm["x_sd"], dtype=float)

    vt = np.asarray(patient_cloud(mu_0, jnp.asarray(omega_0), mech), dtype=float)
    print(f"cloud {vt.shape[0]} patients, {len(names)} parameters, "
          f"emulator {arm_names[0]}")
    print(f"median over parameters: cloud sd log theta {np.median(vt.std(0)):.4f}, "
          f"training sd log theta {np.median(x_sd):.4f}")

    off = (mu_0 - x_mu) / np.maximum(x_sd, 1e-12)
    print(f"\n(mu_0 - x_mu) / x_sd, the fit's centre against the training centre")
    print(f"  median |offset| {np.median(np.abs(off)):.3f}   "
          f"p90 {np.percentile(np.abs(off), 90):.3f}   max {np.abs(off).max():.3f}")
    for thr in (0.5, 1.0, 2.0, 5.0):
        n_off = int((np.abs(off) > thr).sum())
        print(f"  parameters more than {thr:>3.1f} training sd off centre: "
              f"{n_off} of {len(names)}")

    # Per patient rather than per parameter: a cloud can be centred parameter by
    # parameter and still sit outside the training hull jointly.
    zt = (vt - x_mu[None, :]) / np.maximum(x_sd, 1e-12)[None, :]
    d = np.sqrt((zt ** 2).sum(1))
    print(f"\nstandardised distance of each patient from the training centre")
    print(f"  sqrt(P) for reference {np.sqrt(len(names)):.2f}")
    print(f"  cloud   median {np.median(d):.2f}   p10 {np.percentile(d, 10):.2f}"
          f"   p90 {np.percentile(d, 90):.2f}")
    print(f"  of which from the offset alone: "
          f"{np.sqrt((off ** 2).sum()):.2f}")

    order = np.argsort(-np.abs(off))
    print(f"\n{'parameter':<34}{'mu_0':>10}{'x_mu':>10}{'x_sd':>9}"
          f"{'offset':>9}{'omega_0':>9}")
    for j in order[:20]:
        print(f"{names[j][:32]:<34}{mu_0[j]:>10.3f}{x_mu[j]:>10.3f}"
              f"{x_sd[j]:>9.3f}{off[j]:>9.2f}{omega_0[j]:>9.3f}")

    # x_mu should be the same across arms: one pool fed every net.
    print()
    for a in arm_names[1:]:
        o = reorder_arm(load_arm(args.emulator_dir / f"emulator_{a}.pt"), names)
        print(f"{a:<46} max |x_mu - first| "
              f"{np.abs(np.asarray(o['x_mu'], dtype=float) - x_mu).max():.4g}")


if __name__ == "__main__":
    main()
