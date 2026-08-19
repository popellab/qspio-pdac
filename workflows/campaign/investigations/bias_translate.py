#!/usr/bin/env python
"""What the emulator's error costs, in the units the answer is reported in.

Three errors, three consequences, all per readout and all on the same patients.

A shift in the predicted median is a bias on ``mu``, log unit for log unit, since
the fit matches a location row by moving the centre.

A shortfall in the predicted IQR is a bias on ``omega``, but not one for one: the
fit solves ``IQR_pred(omega) = IQR_obs``, so a shortfall of ``delta`` is repaid by
``(1 - delta)^(-1/s) - 1``, where ``s = d log IQR / d log omega`` is that
readout's own sensitivity. A readout with small ``s`` amplifies its own error.

Correlation is per-patient tracking. It does not enter either bias, because the
fit reads quantiles of the cloud and not individual patients, but a low value
means the two clouds agree only in aggregate.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

MIN_SCORED = 200


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--emulator-dir", type=Path, required=True)
    ap.add_argument("--train-dir", type=Path, required=True)
    ap.add_argument("--n-cloud", type=int, default=20000)
    ap.add_argument("--eps", type=float, default=0.1)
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

    from qsp_inference.vpop.mechanism import arm_forward, build_extra_fn, load_arm
    from qsp_inference.vpop.predict import readout_cloud

    mech, parts = build_mechanism(args.root, args.emulator_dir,
                                  n_cloud=args.n_cloud)
    names = list(parts["param_names"])
    mu_0, omega_0, _ = vpop_fit.plug_in(parts)
    omega_0 = np.asarray(omega_0, dtype=float)
    log_R = jnp.asarray(parts["log_R_0"]) if len(parts["aux_order"]) else None
    ro = list(mech.readouts)
    arms = {a: reorder_arm(load_arm(args.emulator_dir / f"emulator_{a}.pt"), names)
            for a in parts["table"].arms()}

    # Emulator against simulator, same patients, from the pool.
    frames, solved = {}, None
    for a in parts["table"].arms():
        df = pd.read_parquet(
            args.train_dir / f"train_{a}.parquet").set_index("sample_index")
        cols = [c for c in df.columns if c.startswith("sp:")]
        ok = (df["status"] == 0).to_numpy() & np.isfinite(
            df[cols].to_numpy(dtype=float)).all(axis=1)
        good = set(df.index[ok])
        solved = good if solved is None else (solved & good)
        frames[a] = df
    idx = np.array(sorted(solved))
    any_df = next(iter(frames.values()))
    lt = jnp.asarray(np.log(any_df.loc[
        idx, [f"param:{n}" for n in names]].to_numpy(dtype=float)))

    emu_b, sim_b = [], []
    for a, t in parts["table"].scenarios:
        want = [f"sp:{s}@{t:g}" for s in parts["species"]]
        sim_b.append(jnp.asarray(frames[a].loc[idx, want].to_numpy(dtype=float)))
        y = arm_forward(arms[a], lt)
        o = {n: i for i, n in enumerate(arms[a]["target_names"])}
        emu_b.append(y[:, jnp.asarray([o[f"{s}@{t:g}"] for s in parts["species"]])])
    aa = (log_R,)
    if mech.extra_at:
        fn = build_extra_fn(arms, parts["table"].scenarios, mech.extra_at)
        aa = aa + ({(s, n): fn(lt, s, n) for s, n in mech.extra_at},)
    E = np.asarray(mech.h_fn(jnp.stack(emu_b), *aa), dtype=float)
    S = np.asarray(mech.h_fn(jnp.stack(sim_b), *aa), dtype=float)
    print(f"{len(idx)} patients solved in every arm")

    # Each readout's own s, on the fit's cloud.
    def iqr_of(scale):
        x = np.asarray(readout_cloud(mu_0, jnp.asarray(omega_0 * scale),
                                     jnp.zeros(0), mech, log_R=log_R), dtype=float)
        out = np.full(x.shape[1], np.nan)
        for j in range(x.shape[1]):
            c = x[np.isfinite(x[:, j]), j]
            if len(c) >= MIN_SCORED:
                out[j] = np.percentile(c, 75) - np.percentile(c, 25)
        return out

    hi, lo = iqr_of(1.0 + args.eps), iqr_of(1.0 - args.eps)
    with np.errstate(divide="ignore", invalid="ignore"):
        s_r = ((np.log(hi) - np.log(lo))
               / (np.log(1 + args.eps) - np.log(1 - args.eps)))

    rows = []
    for j in range(S.shape[1]):
        m = np.isfinite(E[:, j]) & np.isfinite(S[:, j])
        if m.sum() < MIN_SCORED:
            continue
        e, s = E[m, j], S[m, j]
        q_e = np.percentile(e, 75) - np.percentile(e, 25)
        q_s = np.percentile(s, 75) - np.percentile(s, 25)
        if not (q_e > 0 and q_s > 0 and np.isfinite(s_r[j]) and s_r[j] > 0):
            continue
        shortfall = 1.0 - q_e / q_s
        rows.append((
            ro[j],
            np.median(e) - np.median(s),                       # mu bias, log units
            shortfall,                                          # IQR shortfall
            s_r[j],
            (1 - shortfall) ** (-1.0 / s_r[j]) - 1.0,           # omega bias
            np.corrcoef(e, s)[0, 1],
        ))

    loc = np.array([r[1] for r in rows])
    sf = np.array([r[2] for r in rows])
    sv = np.array([r[3] for r in rows])
    ob = np.array([r[4] for r in rows])
    cr = np.array([r[5] for r in rows])
    print(f"{len(rows)} readouts scored\n")
    print(f"{'':<34}{'median':>10}{'p10':>10}{'p90':>10}")
    print(f"{'median shift (log units)':<34}{np.median(loc):>10.4f}"
          f"{np.percentile(loc, 10):>10.4f}{np.percentile(loc, 90):>10.4f}")
    print(f"{'  as a % on the level':<34}"
          f"{np.expm1(np.median(loc)):>9.2%}{np.expm1(np.percentile(loc, 10)):>10.2%}"
          f"{np.expm1(np.percentile(loc, 90)):>10.2%}")
    print(f"{'IQR shortfall':<34}{np.median(sf):>9.2%}"
          f"{np.percentile(sf, 10):>10.2%}{np.percentile(sf, 90):>10.2%}")
    print(f"{'s = dlogIQR/dlogomega':<34}{np.median(sv):>10.3f}"
          f"{np.percentile(sv, 10):>10.3f}{np.percentile(sv, 90):>10.3f}")
    print(f"{'implied omega bias':<34}{np.median(ob):>9.2%}"
          f"{np.percentile(ob, 10):>10.2%}{np.percentile(ob, 90):>10.2%}")
    print(f"{'per-patient correlation':<34}{np.median(cr):>10.4f}"
          f"{np.percentile(cr, 10):>10.4f}{np.percentile(cr, 90):>10.4f}")

    worst = sorted(rows, key=lambda r: -abs(r[4]))[:8]
    print(f"\n{'largest omega bias':<46}{'shift':>8}{'short':>8}"
          f"{'s':>7}{'omega':>9}{'corr':>7}")
    for r in worst:
        print(f"{r[0][:44]:<46}{r[1]:>8.3f}{r[2]:>8.1%}{r[3]:>7.2f}"
              f"{r[4]:>9.1%}{r[5]:>7.3f}")


if __name__ == "__main__":
    main()
