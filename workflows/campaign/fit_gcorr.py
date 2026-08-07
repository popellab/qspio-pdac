#!/usr/bin/env python
"""Fit eq:gcorr's ``alpha`` and ``Gamma`` per arm, from solved cloud patients.

Reads the reduced parquets of a ``make_gcorr_pool`` campaign, pushes the same
theta through the emulator, and regresses the residual in the transform the net
was trained in. Writes ``gcorr_<arm>.npz`` beside the checkpoints.

The penalty is chosen, not set: ``Gamma`` is Q x P against a few hundred solves,
so it is the dial between removing the level error alone and removing the part
that varies across the cloud. The K-fold score is held-out residual variance
after the correction over the same before it, so 1.0 says ``Gamma`` earned
nothing over ``alpha``.

That score is on SPECIES, and the likelihood reads readouts. The two disagree.
Species MSE picks 3000; readout-level correlation picks 1000, in three of three
splits, at a better spread and a lower location bias. A readout is a ratio, so
the common part of the species residual cancels in it and only the differential
part propagates, which a criterion on the species total cannot see. Pass
``--lam 1000`` for this corpus, and re-measure if the emulator changes.

Re-measure with correlation, not with a spread ratio. Correlation is scale-free,
so no added variance moves it. A spread ratio is the opposite: at the
underpenalised end ``Gamma`` fits noise, the noise reads as spread, and every
criterion built on spread rewards it.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

LAMS = [1e-3, 1e-2, 1e-1, 1.0, 3.0, 10.0, 30.0, 100.0, 300.0, 1e3, 3e3, 1e4, 1e5]

#: Matches ``train_emulator.FLOOR_FRAC``. The residual has to be defined against
#: the target the net was fitted to, so the two move together or neither does.
FLOOR_FRAC = 1e-9


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--emulator-dir", type=Path, required=True)
    ap.add_argument("--train-dir", type=Path, required=True,
                    help="reduced parquets of the gcorr campaign")
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--lam", type=float, default=None,
                    help="fix the penalty instead of selecting it")
    ap.add_argument("--n-sub", type=int, default=None,
                    help="fit on the first n solves only, to size the pool")
    ap.add_argument("--out", type=Path, default=None,
                    help="where to write gcorr_<arm>.npz; defaults to --emulator-dir")
    ap.add_argument("--report", type=Path, default=None)
    args = ap.parse_args()

    sys.path.insert(0, str(args.root))
    sys.path.insert(0, str(args.root / "workflows"))
    import jax

    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp
    import pandas as pd
    import vpop_fit

    from qsp_inference.vpop.emulator import arm_forward, load_arm
    from qsp_inference.vpop.gcorr import fit_gcorr, gcorr_path, save_gcorr

    mech, parts = vpop_fit.build_mechanism(args.root, args.emulator_dir)
    mu_0, _, _ = vpop_fit.plug_in(parts)
    mu_0 = np.asarray(mu_0, dtype=float)
    out_dir = args.out or args.emulator_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    report = {}
    for arm_name in parts["table"].arms():
        # Unreordered: the correction is stored in the checkpoint's own parameter
        # order, and reorder_arm permutes it with the net when the fit loads both.
        arm = load_arm(args.emulator_dir / f"emulator_{arm_name}.pt")
        names = list(arm["param_names"])
        targets = list(arm["target_names"])

        df = pd.read_parquet(args.train_dir / f"train_{arm_name}.parquet")
        df = df[df["status"] == 0]
        cols = [f"sp:{t}" for t in targets]
        missing = [c for c in cols if c not in df.columns]
        if missing:
            raise SystemExit(f"{arm_name}: parquet lacks {missing[:3]}")

        Y = df[cols].to_numpy(dtype=float)
        theta = df[[f"param:{n}" for n in names]].to_numpy(dtype=float)
        ok = np.isfinite(Y).all(1) & (theta > 0).all(1)
        Y, theta = Y[ok], theta[ok]
        if args.n_sub:
            Y, theta = Y[:args.n_sub], theta[:args.n_sub]
        log_theta = np.log(theta)

        # The same floor training used, not a second one and not none. A tumour
        # eradicated at day 21 puts V_T.C1 twenty decades under it; un-floored
        # those rows carry residuals of fifty log units, and alpha is a mean, so
        # two percent of them move it by half a unit. The net was never fitted to
        # that value and the correction may not be either.
        floor = FLOOR_FRAC * np.asarray(arm["scale"], dtype=float)
        psi_sim = np.log(np.maximum(Y, floor[None, :]))
        psi_hat = np.asarray(np.log(arm_forward(arm, jnp.asarray(log_theta))),
                             dtype=float)
        R = psi_hat - psi_sim

        path = gcorr_path(log_theta, psi_hat, psi_sim, mu_0, LAMS,
                          folds=args.folds, seed=args.seed)
        best = int(np.nanargmin(path["score"]))
        lam = args.lam if args.lam is not None else LAMS[best]
        g = fit_gcorr(log_theta, psi_hat, psi_sim, mu_0, lam=lam,
                      param_names=names, target_names=targets)
        save_gcorr(out_dir / f"gcorr_{arm_name}.npz", g)

        print(f"\n{arm_name}")
        print(f"  {len(Y)} solves kept of {int(ok.size)}   "
              f"residual sd {R.std(0).mean():.3f} (mean over {len(targets)} targets)")
        print(f"  {'lam':>9}{'held-out score':>16}")
        for lam_k, sc in zip(path["lams"], path["score"]):
            mark = "  <-" if lam_k == lam else ""
            print(f"  {lam_k:>9g}{sc:>16.4f}{mark}")
        report[arm_name] = {"n_fit": int(len(Y)), "n_rows": int(ok.size),
                            "lam": float(lam), "score": path["score"],
                            "lams": path["lams"],
                            "resid_sd_before": R.std(0).tolist(),
                            "targets": targets}

    if args.report:
        args.report.write_text(json.dumps(report, indent=2))
        print(f"\nwrote {args.report}")


if __name__ == "__main__":
    main()
