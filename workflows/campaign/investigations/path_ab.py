#!/usr/bin/env python
"""Same theta, both composition paths; then same path, both theta sets.

The pool and the fit's cloud disagree by a factor of four on readout IQR while
the pool is the wider of the two in log theta, is centred on the same mu_0, and
runs through the same nets. Off-manifold, mis-centred, refused-patient and margin
explanations have each been measured and refuted.

Two things left, and they separate cleanly. Either the two numbers come from two
different pieces of code -- ``readout_cloud`` via ``mech.g_fn``, against
``arm_forward`` with the columns picked by hand -- or they come from the theta.
Part one runs both paths on both theta sets: any disagreement within a column is
a bug in one path.

Part two decomposes the pool draw. The pool is an epistemic mu displacement plus
an inflated between-patient term; the fit's cloud is the between-patient term
alone, at correlation ``R_bp``, which leaves 164 of 271 parameters independent.
A ratio readout cancels coherent movement and accumulates independent movement,
so the two correlations are not interchangeable at equal width.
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
    ap.add_argument("--train-dir", type=Path, required=True)
    ap.add_argument("--n-cloud", type=int, default=16384)
    ap.add_argument("--inflation", type=float, default=1.5)
    ap.add_argument("--seed", type=int, default=4041)
    args = ap.parse_args()

    # This file's own workflows/, not the corpus's. --root is a project root,
    # which for any corpus but this one holds no vpop_fit to import.
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    import jax

    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp
    import pandas as pd
    import vpop_fit
    from vpop_fit import build_mechanism, reorder_arm

    from qsp_inference.vpop.mechanism import prior_cholesky
    from qsp_inference.vpop.mechanism import arm_forward, build_extra_fn, load_arm

    mech, parts = build_mechanism(args.root, args.emulator_dir,
                                  n_cloud=args.n_cloud)
    names = list(parts["param_names"])
    mu_0, omega_0, _ = vpop_fit.plug_in(parts)
    mu_0 = np.asarray(mu_0, dtype=float)
    omega_0 = np.asarray(omega_0, dtype=float)
    log_R = jnp.asarray(parts["log_R_0"]) if len(parts["aux_order"]) else None
    arms = {a: reorder_arm(load_arm(args.emulator_dir / f"emulator_{a}.pt"), names)
            for a in parts["table"].arms()}

    def via_mech(lt):
        """readout_cloud's body, taking log theta directly."""
        y = jnp.stack([mech.g_fn(lt, s) for s in range(mech.n_scenarios)])
        if mech.extra_fn is None or not mech.extra_at:
            return np.asarray(mech.h_fn(y, log_R), dtype=float)
        return np.asarray(mech.h_fn(y, log_R, {
            (s, n): mech.extra_fn(lt, s, n) for s, n in mech.extra_at}), dtype=float)

    def via_arms(lt):
        """arm_forward with the species columns picked by hand."""
        blk = []
        for arm, t in parts["table"].scenarios:
            y = arm_forward(arms[arm], lt)
            o = {n: i for i, n in enumerate(arms[arm]["target_names"])}
            blk.append(y[:, jnp.asarray(
                [o[f"{s}@{t:g}"] for s in parts["species"]])])
        a = (log_R,)
        if mech.extra_at:
            fn = build_extra_fn(arms, parts["table"].scenarios, mech.extra_at)
            a = a + ({(s, n): fn(lt, s, n) for s, n in mech.extra_at},)
        return np.asarray(mech.h_fn(jnp.stack(blk), *a), dtype=float)

    def med_iqr(x):
        v = []
        for j in range(x.shape[1]):
            c = x[np.isfinite(x[:, j]), j]
            if len(c) >= 200:
                v.append(np.percentile(c, 75) - np.percentile(c, 25))
        return float(np.median(v)), len(v)

    df = pd.read_parquet(
        next(args.train_dir.glob("train_*.parquet"))).set_index("sample_index")
    lt_pool = jnp.asarray(
        np.log(df[[f"param:{n}" for n in names]].to_numpy(dtype=float)))
    lt_cloud = jnp.asarray(mu_0[None, :] + omega_0[None, :] * np.asarray(mech.zL))

    print(f"part one: both paths, both theta sets")
    print(f"{'theta set':<16}{'sd log theta':>14}{'via mech.g_fn':>16}"
          f"{'via arm_forward':>18}")
    for label, lt in (("pool on disk", lt_pool), ("fit cloud", lt_cloud)):
        m, _ = med_iqr(via_mech(lt))
        a, _ = med_iqr(via_arms(lt))
        print(f"{label:<16}{np.median(np.asarray(lt, dtype=float).std(0)):>14.4f}"
              f"{m:>16.3f}{a:>18.3f}")

    L_sig, sig_names = prior_cholesky(parts["prior_spec"])
    if list(sig_names) != names:
        raise SystemExit("prior_cholesky returned a different parameter order")
    L_sig = np.asarray(L_sig, dtype=float)
    L_bp = np.asarray(mech.L_R, dtype=float)
    rng = np.random.default_rng(args.seed)
    n = args.n_cloud
    xi = rng.standard_normal((n, len(names)))
    zz = rng.standard_normal((n, len(names)))
    epi = xi @ L_sig.T
    bp = omega_0[None, :] * (zz @ L_bp.T)

    print(f"\npart two: the pool draw, decomposed. inflation {args.inflation:g}")
    print(f"{'draw':<44}{'sd log theta':>14}{'median IQR':>13}")
    for label, block in (
            ("epistemic only            mu_0 + L_sig xi", epi),
            ("between-patient only      mu_0 + w L_bp z", bp),
            ("between-patient inflated  mu_0 + 1.5w L_bp z", args.inflation * bp),
            ("both, as make_gcorr_pool draws it", epi + args.inflation * bp),
            ("epistemic at between-patient width",
             epi * (np.median(omega_0) / max(np.median(L_sig.diagonal()), 1e-12))),
    ):
        lt = jnp.asarray(mu_0[None, :] + block)
        v, _ = med_iqr(via_mech(lt))
        print(f"{label:<44}"
              f"{np.median(np.asarray(lt, dtype=float).std(0)):>14.4f}{v:>13.3f}")


if __name__ == "__main__":
    main()
