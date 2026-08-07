#!/usr/bin/env python
"""Fit eq:gcorr's ``alpha`` and ``Gamma`` per arm, from solved cloud patients.

Reads the reduced parquets of a ``make_gcorr_pool`` campaign, pushes the same
theta through the emulator, and regresses the residual in the transform the net
was trained in. Writes ``gcorr_<arm>.npz`` beside the checkpoints.

The penalty is chosen, not set: ``Gamma`` is Q x P against a few thousand solves,
so it is the dial between removing the level error alone and removing the part
that varies across the cloud.

It is chosen on READOUT correlation, on patients held out of the fit. Two
reasons it is not chosen on species residual variance, which is the obvious
thing and what an earlier version did. A readout is a ratio, so the common part
of the species residual cancels in it and only the differential part propagates,
which a criterion on the species total cannot see; on this corpus the species
criterion picks 3000 and the readout criterion picks 1000, at a better spread and
a lower location bias. And correlation is scale-free, so no amount of added
variance moves it -- where a spread ratio rewards the underpenalised end, at
which ``Gamma`` fits noise and the noise reads as spread.

The selected lam is refitted on every row, since the split exists to choose the
penalty and not to hold anything back from the coefficients that ship.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

LAMS = [10.0, 30.0, 100.0, 300.0, 1e3, 3e3, 1e4, 3e4, 1e5]

#: Matches ``train_emulator.FLOOR_FRAC``. The residual has to be defined against
#: the target the net was fitted to, so the two move together or neither does.
FLOOR_FRAC = 1e-9

#: A readout scored on fewer patients than this is skipped, not trusted.
MIN_SCORED = 200


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--emulator-dir", type=Path, required=True)
    ap.add_argument("--train-dir", type=Path, required=True,
                    help="reduced parquets of the gcorr campaign")
    ap.add_argument("--lam", type=float, default=None,
                    help="fix the penalty instead of selecting it")
    ap.add_argument("--select-frac", type=float, default=0.4,
                    help="patients held out of the fit to choose lam on")
    ap.add_argument("--seed", type=int, default=0)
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
    from vpop_fit import build_mechanism, reorder_arm

    from qsp_inference.vpop.emulator import arm_forward, build_extra_fn, load_arm
    from qsp_inference.vpop.gcorr import fit_gcorr, save_gcorr

    mech, parts = build_mechanism(args.root, args.emulator_dir)
    mu_0 = np.asarray(vpop_fit.plug_in(parts)[0], dtype=float)
    arm_names = list(parts["table"].arms())
    out_dir = args.out or args.emulator_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    frames, solved_all = {}, None
    for arm in arm_names:
        df = pd.read_parquet(
            args.train_dir / f"train_{arm}.parquet").set_index("sample_index")
        cols = [c for c in df.columns if c.startswith("sp:")]
        ok = (df["status"] == 0).to_numpy() & np.isfinite(
            df[cols].to_numpy(dtype=float)).all(axis=1)
        good = set(df.index[ok])
        solved_all = good if solved_all is None else (solved_all & good)
        frames[arm] = df
    joint = np.array(sorted(solved_all))
    if len(joint) < 3 * MIN_SCORED:
        raise SystemExit(
            f"{len(joint)} patients solved in every arm. h_r contrasts arms, so "
            f"the penalty cannot be chosen on a readout with fewer.")

    rng = np.random.default_rng(args.seed)
    sel = set(joint[rng.permutation(len(joint))[:int(args.select_frac * len(joint))]])
    print(f"{len(joint)} solved in every arm; {len(sel)} held out to choose lam")

    def prepare(arm_name, drop):
        """``(log_theta, psi_hat, psi_sim)`` for one arm, minus ``drop``."""
        arm = load_arm(args.emulator_dir / f"emulator_{arm_name}.pt")
        names, targets = list(arm["param_names"]), list(arm["target_names"])
        df = frames[arm_name]
        keep = [i for i in df.index if i not in drop]
        d = df.loc[keep]
        d = d[d["status"] == 0]
        Y = d[[f"sp:{t}" for t in targets]].to_numpy(dtype=float)
        th = d[[f"param:{n}" for n in names]].to_numpy(dtype=float)
        ok = np.isfinite(Y).all(1) & (th > 0).all(1)
        Y, lt = Y[ok], np.log(th[ok])
        # The same floor training used, not a second one and not none. A tumour
        # eradicated at day 21 puts V_T.C1 twenty decades under it; un-floored
        # those rows carry residuals of fifty log units, and alpha is a mean.
        floor = FLOOR_FRAC * np.asarray(arm["scale"], dtype=float)
        psi_hat = np.asarray(np.log(arm_forward(arm, jnp.asarray(lt))), dtype=float)
        return arm, names, targets, lt, psi_hat, np.log(np.maximum(Y, floor[None, :]))

    log_R_0 = jnp.asarray(parts["log_R_0"]) if len(parts["aux_order"]) else None
    ev = np.array(sorted(sel))
    any_df = next(iter(frames.values()))
    lt_ev = jnp.asarray(np.log(any_df.loc[
        ev, [f"param:{n}" for n in parts["param_names"]]].to_numpy(dtype=float)))

    def readout_corr(gcorrs):
        """Median over readouts of corr(emulator, simulator) on the held-out set."""
        arms = {}
        for a in arm_names:
            path = args.emulator_dir / f"emulator_{a}.pt"
            arms[a] = reorder_arm(load_arm(path, gcorr=gcorrs[a]) if gcorrs
                                  else load_arm(path), parts["param_names"])
        block, sim = [], []
        for arm, t in parts["table"].scenarios:
            want = [f"sp:{s}@{t:g}" for s in parts["species"]]
            sim.append(jnp.asarray(frames[arm].loc[ev, want].to_numpy(dtype=float)))
            y = arm_forward(arms[arm], lt_ev)
            order = {n: i for i, n in enumerate(arms[arm]["target_names"])}
            block.append(y[:, jnp.asarray([order[f"{s}@{t:g}"] for s in parts["species"]])])
        extra = None
        if mech.extra_at:
            fn = build_extra_fn(arms, parts["table"].scenarios, mech.extra_at)
            extra = {(s, n): fn(lt_ev, s, n) for s, n in mech.extra_at}
        a = (log_R_0,) if extra is None else (log_R_0, extra)
        E = np.asarray(mech.h_fn(jnp.stack(block), *a), dtype=float)
        S = np.asarray(mech.h_fn(jnp.stack(sim), *a), dtype=float)
        out = []
        for j in range(S.shape[1]):
            m = np.isfinite(E[:, j]) & np.isfinite(S[:, j])
            if m.sum() < MIN_SCORED or E[m, j].std() <= 0 or S[m, j].std() <= 0:
                continue
            out.append(np.corrcoef(E[m, j], S[m, j])[0, 1])
        return float(np.nanmedian(out)), len(out)

    lam = args.lam
    path_report = None
    if lam is None:
        prep = {a: prepare(a, sel) for a in arm_names}
        base, n_ro = readout_corr(None)
        print(f"\nchoosing lam on {n_ro} readouts, {len(ev)} held-out patients")
        print(f"{'lam':>9}{'readout corr':>15}")
        print(f"{'none':>9}{base:>15.4f}")
        path_report = {"lams": [], "corr": [], "uncorrected": base,
                       "n_readouts": n_ro}
        for cand in LAMS:
            g = {a: fit_gcorr(prep[a][3], prep[a][4], prep[a][5], mu_0, lam=cand,
                              param_names=prep[a][1], target_names=prep[a][2])
                 for a in arm_names}
            c, _ = readout_corr(g)
            path_report["lams"].append(cand)
            path_report["corr"].append(c)
            print(f"{cand:>9g}{c:>15.4f}")
        lam = LAMS[int(np.nanargmax(path_report["corr"]))]
        print(f"\nselected lam={lam:g} "
              f"({max(path_report['corr']):.4f} against {base:.4f} uncorrected)")

    # Refit on every row: the split chose the penalty, and holding rows back from
    # the shipped coefficients would buy nothing once it has.
    report = {"lam": float(lam), "selection": path_report, "arms": {}}
    print()
    for arm_name in arm_names:
        arm, names, targets, lt, psi_hat, psi_sim = prepare(arm_name, frozenset())
        g = fit_gcorr(lt, psi_hat, psi_sim, mu_0, lam=lam,
                      param_names=names, target_names=targets)
        save_gcorr(out_dir / f"gcorr_{arm_name}.npz", g)
        R = psi_hat - psi_sim
        print(f"{arm_name[:44]:<46}{len(lt):>6} solves  "
              f"residual sd {R.std(0).mean():.3f}")
        report["arms"][arm_name] = {
            "n_fit": int(len(lt)), "resid_sd": R.std(0).tolist(),
            "targets": targets}

    if args.report:
        args.report.parent.mkdir(parents=True, exist_ok=True)
        args.report.write_text(json.dumps(report, indent=2))
        print(f"\nwrote {args.report}")


if __name__ == "__main__":
    main()
