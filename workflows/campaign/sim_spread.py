#!/usr/bin/env python
"""Is a readout IQR of ten log units the emulator's doing, or the model's?

``omega_sensitivity`` found the emulator's cloud at phi_0 has a median readout
IQR near ten log units -- a factor of 20,000 between the quartiles -- and that it
FALLS as omega widens. Screening to the patients the status head admits does not
change either fact.

The pool that fitted eq:gcorr holds real simulated species for patients drawn at
phi_0 and solved in every arm. Composing h_r on those, and on the emulator's
prediction for the same patients, separates the two possible causes: a surrogate
misbehaving where the fit reads it, or a cloud that really is this wide.

Also reports whether the width is a spread or a gap. Every interpercentile range
of a two-component mixture that straddles the split measures the same distance,
so IQR / (p40-p60) near 1 says the readout is bimodal and its IQR is reporting a
mixing fraction rather than a width.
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
    ap.add_argument("--gcorr-dir", type=Path, default=None)
    args = ap.parse_args()

    sys.path.insert(0, str(args.root))
    sys.path.insert(0, str(args.root / "workflows"))
    import jax

    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp
    import pandas as pd
    import vpop_fit
    from vpop_fit import build_mechanism, reorder_arm

    from qsp_inference.vpop.emulator import arm_forward, build_extra_fn, load_arm

    mech, parts = build_mechanism(args.root, args.emulator_dir)
    arm_names = list(parts["table"].arms())

    frames, solved = {}, None
    for arm in arm_names:
        df = pd.read_parquet(
            args.train_dir / f"train_{arm}.parquet").set_index("sample_index")
        cols = [c for c in df.columns if c.startswith("sp:")]
        ok = (df["status"] == 0).to_numpy() & np.isfinite(
            df[cols].to_numpy(dtype=float)).all(axis=1)
        good = set(df.index[ok])
        solved = good if solved is None else (solved & good)
        frames[arm] = df
    idx = np.array(sorted(solved))
    print(f"{len(idx)} patients solved in every arm, drawn at phi_0")

    arms = {a: reorder_arm(
        load_arm(args.emulator_dir / f"emulator_{a}.pt",
                 gcorr=(args.gcorr_dir / f"gcorr_{a}.npz") if args.gcorr_dir
                 else None),
        parts["param_names"]) for a in arm_names}
    any_df = next(iter(frames.values()))
    lt = jnp.asarray(np.log(any_df.loc[
        idx, [f"param:{n}" for n in parts["param_names"]]].to_numpy(dtype=float)))

    block, sim = [], []
    for arm, t in parts["table"].scenarios:
        want = [f"sp:{s}@{t:g}" for s in parts["species"]]
        sim.append(jnp.asarray(frames[arm].loc[idx, want].to_numpy(dtype=float)))
        y = arm_forward(arms[arm], lt)
        order = {n: i for i, n in enumerate(arms[arm]["target_names"])}
        block.append(y[:, jnp.asarray(
            [order[f"{s}@{t:g}"] for s in parts["species"]])])

    extra = None
    if mech.extra_at:
        fn = build_extra_fn(arms, parts["table"].scenarios, mech.extra_at)
        extra = {(s, n): fn(lt, s, n) for s, n in mech.extra_at}
    a = (jnp.asarray(parts["log_R_0"]),) if len(parts["aux_order"]) else (None,)
    if extra is not None:
        a = a + (extra,)
    E = np.asarray(mech.h_fn(jnp.stack(block), *a), dtype=float)
    S = np.asarray(mech.h_fn(jnp.stack(sim), *a), dtype=float)

    ls_sim = np.concatenate(
        [np.log(np.maximum(np.asarray(s, dtype=float), 1e-300)) for s in sim], 1)
    ls_emu = np.concatenate(
        [np.log(np.maximum(np.asarray(b, dtype=float), 1e-300)) for b in block], 1)
    print(f"\nlog species sd, median over columns:  "
          f"simulator {np.median(ls_sim.std(0)):.3f}   "
          f"emulator {np.median(ls_emu.std(0)):.3f}")
    far = (ls_sim < np.median(ls_sim, 0)[None, :] - 5.0).mean(0)
    print(f"simulated species columns with >1% of patients 5+ log units below "
          f"their own median: {int((far > 0.01).sum())} of {ls_sim.shape[1]} "
          f"(max {far.max():.1%})")

    def stats(x):
        p = np.percentile(x, [10, 25, 40, 60, 75, 90])
        return p[4] - p[1], p[3] - p[2], p[5] - p[0]

    rows = []
    for j in range(S.shape[1]):
        m = np.isfinite(E[:, j]) & np.isfinite(S[:, j])
        if m.sum() < MIN_SCORED:
            continue
        iq_s, mid_s, dec_s = stats(S[m, j])
        iq_e, _, _ = stats(E[m, j])
        rows.append((mech.readouts[j], iq_s, iq_e,
                     iq_s / mid_s if mid_s > 0 else np.inf, int(m.sum())))
    print(f"\n{len(rows)} readouts scored")
    iq_s = np.array([r[1] for r in rows])
    iq_e = np.array([r[2] for r in rows])
    shape = np.array([r[3] for r in rows])
    print(f"readout IQR in log units, median over readouts:  "
          f"simulator {np.median(iq_s):.3f}   emulator {np.median(iq_e):.3f}")
    print(f"  simulator IQR p10 {np.percentile(iq_s, 10):.3f}  "
          f"p90 {np.percentile(iq_s, 90):.3f}  max {iq_s.max():.3f}")
    print(f"  readouts whose simulated IQR exceeds 2 log units: "
          f"{int((iq_s > 2).sum())} of {len(rows)}")
    print(f"\nIQR / (p40-p60), simulator. ~2.7 is a lognormal, ~1 is a gap.")
    print(f"  median {np.median(shape):.2f}   "
          f"readouts below 1.5: {int((shape < 1.5).sum())} of {len(rows)}")

    # The same emulator on theta the simulator accepted and theta it refused.
    # No status head and no proxy: the pool records what actually happened. The
    # species head saw only the accepted ones, so the refused block is what it
    # does with no training signal, and the fit's cloud is mostly that block.
    all_idx = np.array(sorted(set().union(*(set(f.index) for f in frames.values()))))
    solved_mask = np.isin(all_idx, idx)
    lt_all = jnp.asarray(np.log(any_df.loc[
        all_idx, [f"param:{n}" for n in parts["param_names"]]].to_numpy(dtype=float)))
    blk = []
    for arm, t in parts["table"].scenarios:
        y = arm_forward(arms[arm], lt_all)
        o = {n: i for i, n in enumerate(arms[arm]["target_names"])}
        blk.append(y[:, jnp.asarray([o[f"{s}@{t:g}"] for s in parts["species"]])])
    aa = (jnp.asarray(parts["log_R_0"]),) if len(parts["aux_order"]) else (None,)
    if mech.extra_at:
        f2 = build_extra_fn(arms, parts["table"].scenarios, mech.extra_at)
        aa = aa + ({(s, n): f2(lt_all, s, n) for s, n in mech.extra_at},)
    A = np.asarray(mech.h_fn(jnp.stack(blk), *aa), dtype=float)
    print(f"\nemulator readout IQR by what the SIMULATOR did with that theta")
    print(f"  {int(solved_mask.sum())} solved in every arm, "
          f"{int((~solved_mask).sum())} refused by at least one")
    for label, sel in (("solved", solved_mask), ("refused", ~solved_mask)):
        v = []
        for j in range(A.shape[1]):
            c = A[sel, j][np.isfinite(A[sel, j])]
            if len(c) >= MIN_SCORED:
                v.append(np.percentile(c, 75) - np.percentile(c, 25))
        print(f"  {label:<8} median IQR {np.median(v):>8.3f}   "
              f"p90 {np.percentile(v, 90):>8.3f}   n readouts {len(v)}")
    lts = np.asarray(lt_all, dtype=float)
    print(f"  sd log theta: solved {np.median(lts[solved_mask].std(0)):.3f}   "
          f"refused {np.median(lts[~solved_mask].std(0)):.3f}")

    order = np.argsort(-iq_s)
    print(f"\n{'widest simulated readouts':<48}{'IQR sim':>9}{'IQR emu':>9}"
          f"{'shape':>8}{'n':>7}")
    for k in order[:12]:
        r = rows[k]
        print(f"{r[0][:46]:<48}{r[1]:>9.3f}{r[2]:>9.3f}{r[3]:>8.2f}{r[4]:>7d}")
    print(f"\n{'narrowest simulated readouts':<48}{'IQR sim':>9}{'IQR emu':>9}"
          f"{'shape':>8}{'n':>7}")
    for k in order[-8:]:
        r = rows[k]
        print(f"{r[0][:46]:<48}{r[1]:>9.3f}{r[2]:>9.3f}{r[3]:>8.2f}{r[4]:>7d}")


if __name__ == "__main__":
    main()
