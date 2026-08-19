#!/usr/bin/env python
"""The metric ``h_r`` induces on species error, as a per-arm matrix to train under.

Plain MSE says every species matters equally and every error matters equally.
The likelihood reads readouts, and a readout is a ratio: for
``h = log A - log B`` the Jacobian row is ``(+1, -1)``, so ``J' J`` annihilates
the common mode and scores only the difference. Training under ``J' J`` therefore
spends capacity on the differential error that propagates and ignores the common
error that cancels -- which is the component eq:gcorr's ``Gamma`` was found to be
removing, at 2% of species residual variance and most of what reaches ``h_r``.

Writes ``hr_metric.npz``: per arm, a Cholesky factor ``L`` with ``M = L L'`` in
the STANDARDISED units ``train_emulator`` works in, so the trainer applies it as
``|| (y_hat - t) @ L ||^2`` with no further scaling.

The Jacobian is patient-dependent, so ``M`` is its average over a sample of the
cloud, which is the right object: ``E[|| J d ||^2] = d' E[J'J] d``.

Cross-arm readouts are represented only by their own arm's block. A fold change
contrasting two arms has Jacobian entries in both, and the cancellation between
them cannot be expressed in a per-arm loss. Composing the loss through ``h_r``
itself is what would capture it, at the cost of training the five nets jointly.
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
    ap.add_argument("--emulator-dir", type=Path, required=True,
                    help="only to assemble the mechanism and read t_sd")
    ap.add_argument("--train-dir", type=Path, required=True,
                    help="cloud parquets; the Jacobian is averaged over them")
    ap.add_argument("--n-patients", type=int, default=256)
    ap.add_argument("--ridge", type=float, default=0.05,
                    help="weight on the identity, mixed in after normalisation. A "
                         "species in no readout gets zero weight otherwise, and "
                         "the net would stop fitting it entirely.")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    # This file's own workflows/, not the corpus's. --root is a project root,
    # which for any corpus but this one holds no vpop_fit to import.
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    import jax

    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp
    import pandas as pd
    import vpop_fit
    from vpop_fit import build_mechanism, reorder_arm

    from qsp_inference.vpop.mechanism import arm_forward, build_extra_fn, load_arm

    mech, parts = build_mechanism(args.root, args.emulator_dir)
    arm_names = list(parts["table"].arms())
    species = list(parts["species"])
    scenarios = list(parts["table"].scenarios)
    S, Q = len(scenarios), len(species)

    frames, keep = {}, None
    for a in arm_names:
        df = pd.read_parquet(
            args.train_dir / f"train_{a}.parquet").set_index("sample_index")
        cols = [c for c in df.columns if c.startswith("sp:")]
        ok = (df["status"] == 0).to_numpy() & np.isfinite(
            df[cols].to_numpy(dtype=float)).all(axis=1)
        good = set(df.index[ok])
        keep = good if keep is None else (keep & good)
        frames[a] = df
    idx = np.array(sorted(keep))
    rng = np.random.default_rng(args.seed)
    idx = idx[rng.permutation(len(idx))[:args.n_patients]]
    print(f"{len(idx)} patients sampled for the Jacobian")

    # log species is the argument the metric is defined on, since that is what
    # the net predicts and what h_r takes logs of.
    log_y = np.stack([
        np.log(np.maximum(frames[a].loc[idx, [f"sp:{s}@{t:g}" for s in species]]
                          .to_numpy(dtype=float), 1e-300))
        for a, t in scenarios])                                  # (S, N, Q)

    log_R_0 = jnp.asarray(parts["log_R_0"]) if len(parts["aux_order"]) else None
    extra = None
    if mech.extra_at:
        arms = {a: reorder_arm(load_arm(args.emulator_dir / f"emulator_{a}.pt"),
                               parts["param_names"]) for a in arm_names}
        lt = jnp.asarray(np.log(next(iter(frames.values())).loc[
            idx, [f"param:{n}" for n in parts["param_names"]]].to_numpy(dtype=float)))
        fn = build_extra_fn(arms, scenarios, mech.extra_at)
        extra = {(s, n): fn(lt, s, n) for s, n in mech.extra_at}

    def h_of_log(v):
        """``h_r`` as a function of log species, one patient, shape (S, Q)."""
        y = jnp.exp(v)[:, None, :]
        a = (log_R_0,) if extra is None else (log_R_0, extra_one)
        return mech.h_fn(y, *a)[0]

    # Per patient, so the precomposed channel is that patient's own value.
    accum = np.zeros((S * Q, S * Q))
    n_ok = 0
    for i in range(len(idx)):
        extra_one = (None if extra is None
                     else {k: v[i:i + 1] for k, v in extra.items()})
        J = np.asarray(jax.jacobian(h_of_log)(jnp.asarray(log_y[:, i, :])),
                       dtype=float)                              # (M, S, Q)
        Jf = J.reshape(J.shape[0], S * Q)
        if not np.isfinite(Jf).all():
            continue
        accum += Jf.T @ Jf
        n_ok += 1
    if not n_ok:
        raise SystemExit("no patient produced a finite Jacobian")
    accum /= n_ok
    print(f"{n_ok} patients contributed a finite Jacobian")

    # Each arm reads the block of (scenario, species) pairs it emits, in the
    # checkpoint's own target order so the trainer can apply it column-wise.
    out, meta = {}, {}
    for a in arm_names:
        arm = load_arm(args.emulator_dir / f"emulator_{a}.pt")
        targets = list(arm["target_names"])
        # A precomposed target is not a species: it reaches h_r through extra_fn
        # as log(extra), so its Jacobian entry is 1 against its own readout and 0
        # against every species. It gets a unit diagonal rather than a row of
        # accum, which has no column for it.
        pos, pre = [], []
        for j, t_name in enumerate(targets):
            sp, _, tm = t_name.rpartition("@")
            if sp not in species:
                pre.append(j)
                continue
            k = next(k for k, (an, tt) in enumerate(scenarios)
                     if an == a and f"{tt:g}" == tm)
            pos.append((j, k * Q + species.index(sp)))
        M = np.zeros((len(targets), len(targets)))
        rows = [j for j, _ in pos]
        M[np.ix_(rows, rows)] = accum[np.ix_([q for _, q in pos],
                                             [q for _, q in pos])]
        for j in pre:
            M[j, j] = 1.0
        if pre:
            print(f"  {[targets[j] for j in pre]} precomposed, unit diagonal")

        # Standardised units: the trainer's residual is (log y - t_mu)/t_sd, so
        # the metric picks up t_sd on both sides.
        sd = np.asarray(arm["t_sd"], dtype=float)
        M = M * sd[:, None] * sd[None, :]
        # Trace-normalise so the metric loss sits at the scale of an MSE and the
        # blend weight means the same thing across arms.
        M = M / max(np.trace(M) / len(targets), 1e-300)
        M = (1.0 - args.ridge) * M + args.ridge * np.eye(len(targets))
        w, V = np.linalg.eigh(M)
        L = V @ np.diag(np.sqrt(np.maximum(w, 0.0)))
        out[a] = L
        meta[a] = {"targets": targets, "cond": float(w.max() / max(w.min(), 1e-30)),
                   "eig_min": float(w.min()), "eig_max": float(w.max()),
                   "frac_below_ridge": float((w <= args.ridge * 1.01).mean())}
        print(f"{a[:44]:<46}{len(targets):>4} targets  cond {meta[a]['cond']:>9.1f}  "
              f"{meta[a]['frac_below_ridge']:>5.0%} at the ridge floor")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    np.savez(args.out, **{f"L_{a}": out[a] for a in arm_names},
             arms=np.asarray(arm_names), ridge=np.asarray(args.ridge))
    args.out.with_suffix(".json").write_text(json.dumps(meta, indent=2))
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
