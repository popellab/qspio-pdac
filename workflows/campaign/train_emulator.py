#!/usr/bin/env python
"""theta -> species surrogate, one shared-trunk net per arm. Runs on the cluster.

Same contract as ``workflows/nn_emulator.py`` -- same trunk, same seed-0 split,
same error-budget definitions -- with the target moved from observables to
species. That move is the point: eq:disc puts ``beta`` between ``g`` and ``h_r``,
so a surrogate that emits ``h_r(y)`` cannot express it, and ``h_r`` has to
compose on our side from species the surrogate emits.

Raw species out, not log species: ``h_r`` forms ratios and sums, and eq:disc
scales by ``e^beta``. The net learns ``log x`` and inverts with ``exp``, which is
positive by construction. That matters because ``h_r`` takes logs, so a surrogate
that can emit a negative cell count produces NaN rather than a bad number.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

HIDDEN = (512, 512, 256)
DROPOUT = 0.05
EPOCHS, BATCH, PATIENCE = 300, 512, 25
LR, WEIGHT_DECAY = 2e-3, 1e-4
TEST_FRAC, VAL_FRAC = 0.1, 0.1
# Log needs a floor. Relative to each species' p75, so it means the same thing
# across species that differ by orders of magnitude.
FLOOR_FRAC = 1e-9
TRANSFORM = "log"
SPLIT_SEED = 0


def _make_net(P: int, K: int):
    import torch.nn as nn

    layers, prev = [], P
    for i, h in enumerate(HIDDEN):
        layers += [nn.Linear(prev, h), nn.SiLU()]
        if i < len(HIDDEN) - 1:
            layers += [nn.Dropout(DROPOUT)]
        prev = h
    layers += [nn.Linear(prev, K)]
    return nn.Sequential(*layers)


def load_arm(path: Path):
    """Reduced table -> ``(log_theta, species, param_names, target_names)``, successes only."""
    df = pd.read_parquet(path)
    params = sorted(c for c in df.columns if c.startswith("param:"))
    targets = sorted(c for c in df.columns if c.startswith("sp:"))
    if not params or not targets:
        raise SystemExit(f"{path}: expected param: and sp: columns")

    ok = df["status"].to_numpy() == 0
    Y = df[targets].to_numpy(dtype=np.float64)
    keep = ok & np.isfinite(Y).all(axis=1)
    dropped_nan = int(ok.sum() - keep.sum())
    if dropped_nan:
        print(f"  {dropped_nan} status-0 rows carried non-finite species; dropped")

    X = np.log(df.loc[keep, params].to_numpy(dtype=np.float64))
    # sample_index is the row's position in the shared theta pool, and failed
    # solves are dropped above, so positions shift. It is the only way to say
    # which surviving rows are the scoring block.
    idx = (df.loc[keep, "sample_index"].to_numpy()
           if "sample_index" in df else np.arange(int(keep.sum())))
    return X, Y[keep], [p[6:] for p in params], [t[3:] for t in targets], idx


def _r2(net, X, Y, idx, x_mu, x_sd, t_mu, t_sd, to, torch):
    """R^2 per species, in species space so the number means what it says."""
    if not len(idx):
        return None, None, None
    with torch.no_grad():
        pred = np.exp(net(to((X[idx] - x_mu) / x_sd)).cpu().numpy() * t_sd + t_mu)
    true = Y[idx]
    resid = pred - true
    ss_res = (resid ** 2).sum(0)
    ss_tot = ((true - true.mean(0)) ** 2).sum(0)
    # A species with no variance has no R^2, and dividing anyway turns "constant"
    # into a huge negative number that reads as catastrophic failure.
    scale_ref = np.maximum(np.abs(true).max(0), 1e-30)
    degenerate = ss_tot <= (1e-12 * len(true)) * scale_ref ** 2
    return (np.where(degenerate, np.nan, 1.0 - ss_res / np.where(degenerate, 1.0, ss_tot)),
            resid.std(0), degenerate)


def train(X: np.ndarray, Y: np.ndarray, seed: int = 0, score_i=None):
    import torch

    device = ("cuda" if torch.cuda.is_available()
              else "mps" if torch.backends.mps.is_available() else "cpu")
    N, P = X.shape
    K = Y.shape[1]

    # Log, not asinh. asinh was chosen to stay smooth through zero, but no species
    # here is zero: V_T.CD8_vic, the one it was chosen for, has a p75 of 8.7e3 in
    # the baseline arm. What asinh costs is real: sinh is unbounded below, so the
    # surrogate emits negative cell counts for about a quarter of patients and
    # every readout that takes a log of them returns NaN. exp is positive by
    # construction. It also weights relative rather than absolute error, which is
    # what the cohort statistics are computed from.
    scale = np.maximum(np.percentile(np.abs(Y), 75, axis=0), 1e-30)
    T = np.log(np.maximum(Y, FLOOR_FRAC * scale))

    # ``score_i`` is the campaign's scoring block: rows drawn iid from the same
    # law as the design rather than carved out of it. The draft asks for exactly
    # that -- "score on an independent draw from the same law, not on a split of
    # the design, since a low-discrepancy sequence leaves its halves interleaved"
    # -- because a held-out Sobol point sits between training points in every low
    # dimensional projection, which is what a net actually exploits.
    #
    # The split-based number is still computed and reported beside it. The claim
    # that the split is optimistic is a claim about this emulator on this design,
    # and having both numbers settles it rather than assuming it.
    design = np.setdiff1d(np.arange(N), np.asarray(score_i, dtype=int)
                          if score_i is not None else np.empty(0, int))
    rng = np.random.default_rng(SPLIT_SEED)
    perm = design[rng.permutation(len(design))]
    n_test = int(TEST_FRAC * len(design))
    n_val = int(VAL_FRAC * len(design))
    test_i, val_i, tr_i = perm[:n_test], perm[n_test:n_test + n_val], perm[n_test + n_val:]

    x_mu, x_sd = X[tr_i].mean(0), X[tr_i].std(0) + 1e-12
    t_mu, t_sd = T[tr_i].mean(0), T[tr_i].std(0) + 1e-12
    to = lambda A: torch.tensor(A, dtype=torch.float32, device=device)  # noqa: E731
    Xtr, Ttr = to((X[tr_i] - x_mu) / x_sd), to((T[tr_i] - t_mu) / t_sd)
    Xva, Tva = to((X[val_i] - x_mu) / x_sd), to((T[val_i] - t_mu) / t_sd)

    torch.manual_seed(seed)
    net = _make_net(P, K).to(device)
    opt = torch.optim.AdamW(net.parameters(), lr=LR, weight_decay=WEIGHT_DECAY)
    lossf = torch.nn.MSELoss()

    best, best_state, bad, epochs_run = np.inf, None, 0, 0
    for ep in range(EPOCHS):
        epochs_run = ep + 1
        net.train()
        idx = torch.randperm(len(Xtr), device=device)
        for b in range(0, len(idx), BATCH):
            j = idx[b:b + BATCH]
            opt.zero_grad()
            lossf(net(Xtr[j]), Ttr[j]).backward()
            opt.step()
        net.eval()
        with torch.no_grad():
            v = float(lossf(net(Xva), Tva))
        if v < best - 1e-6:
            best, bad = v, 0
            best_state = {k: t.detach().cpu().clone() for k, t in net.state_dict().items()}
        else:
            bad += 1
            if bad >= PATIENCE:
                break
    net.load_state_dict({k: v.to(device) for k, v in best_state.items()})

    args = (net, X, Y, None, x_mu, x_sd, t_mu, t_sd, to, torch)
    r2_split, sd_split, degen_split = _r2(*args[:3], test_i, *args[4:])
    r2_score, sd_score, degen_score = (
        _r2(*args[:3], np.asarray(score_i, dtype=int), *args[4:])
        if score_i is not None and len(score_i) else (None, None, None))

    # The independent draw is the reported number when there is one. The split is
    # kept beside it, never in place of it.
    r2 = r2_split if r2_score is None else r2_score
    return net, {
        "device": device, "epochs": epochs_run, "n_train": len(tr_i),
        "n_val": len(val_i), "n_test": len(test_i),
        "n_score": 0 if r2_score is None else len(score_i),
        "x_mu": x_mu, "x_sd": x_sd, "t_mu": t_mu, "t_sd": t_sd, "scale": scale,
        "r2": r2,
        "resid_sd": sd_split if r2_score is None else sd_score,
        "degenerate": degen_split if r2_score is None else degen_score,
        "r2_split": r2_split, "r2_score": r2_score,
        "scored_on": "split of the design" if r2_score is None else "independent draw",
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--train-dir", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--pool-meta", type=Path, default=None,
                    help="pool_meta.json from make_pool; defaults to "
                         "<train-dir>/pool_meta.json. Carries n_design, which is "
                         "what marks the scoring block.")
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    import torch

    args.out.mkdir(parents=True, exist_ok=True)
    # make_pool writes pool_meta next to theta.csv, which is not necessarily
    # where the reduced parquets land, so the path is explicit and only falls
    # back to the train dir rather than assuming it.
    meta_path = args.pool_meta or (args.train_dir / "pool_meta.json")
    n_design = None
    if meta_path.exists():
        n_design = json.loads(meta_path.read_text()).get("n_design")
    if n_design is None:
        print(f"  no n_design at {meta_path}: scoring on a split of the design, "
              f"which the draft warns is optimistic. Point --pool-meta at the "
              f"pool's pool_meta.json, or rerun make_pool for a scoring block.")
    report = {}
    for path in sorted(args.train_dir.glob("train_*.parquet")):
        arm = path.stem[len("train_"):]
        print(f"\n=== {arm}")
        X, Y, params, targets, sample_index = load_arm(path)
        print(f"  {X.shape[0]} usable rows, {X.shape[1]} params -> {Y.shape[1]} targets")
        # Rows at or past n_design are the scoring block, drawn iid from the same
        # law rather than carved out of the design. Absent n_design the campaign
        # predates the block and the split is all there is; say so rather than
        # silently reporting a different number under the same name.
        score_i = (np.flatnonzero(sample_index >= n_design)
                   if n_design is not None else None)
        if score_i is not None and not len(score_i):
            raise SystemExit(
                f"{path}: pool_meta says n_design={n_design} but no row survived past "
                f"it. The scoring block never ran, or the parquet is from an older pool.")
        net, m = train(X, Y, seed=args.seed, score_i=score_i)
        torch.save(
            {"state_dict": net.state_dict(), "hidden": list(HIDDEN),
             "param_names": params, "target_names": targets,
             # Recorded, not assumed: a checkpoint read back under the wrong
             # inverse returns plausible numbers and nothing catches it.
             "transform": TRANSFORM,
             **{k: m[k] for k in ("x_mu", "x_sd", "t_mu", "t_sd", "scale")}},
            args.out / f"emulator_{arm}.pt",
        )
        live = ~m["degenerate"]
        order = np.argsort(np.where(live, m["r2"], np.inf))
        report[arm] = {
            "n_train": m["n_train"], "n_test": m["n_test"], "epochs": m["epochs"],
            "device": m["device"], "n_scored": int(live.sum()),
            "constant_targets": [targets[i] for i in np.flatnonzero(m["degenerate"])],
            "scored_on": m["scored_on"], "n_score": m["n_score"],
            "r2_split_median": (float(np.nanmedian(m["r2_split"][np.isfinite(m["r2_split"])]))
                                if np.isfinite(m["r2_split"]).any() else None),
            "r2_median": float(np.nanmedian(m["r2"])) if live.any() else None,
            "r2_min": float(np.nanmin(m["r2"])) if live.any() else None,
            "worst": [targets[i] for i in order[: min(3, int(live.sum()))]],
        }
        if m["r2_score"] is not None:
            sp, sc = m["r2_split"], m["r2_score"]
            ok = np.isfinite(sp) & np.isfinite(sc)
            print(f"  scored on an independent draw ({m['n_score']} rows). "
                  f"Split of the design gives median {np.nanmedian(sp[ok]):.4f} "
                  f"against {np.nanmedian(sc[ok]):.4f} here; the gap is what a "
                  f"split-based number was overstating.")
        print(f"  held-out R2  median {report[arm]['r2_median']:.4f}  "
              f"min {report[arm]['r2_min']:.4f}  over {int(live.sum())}/{len(targets)} "
              f"targets  ({m['epochs']} epochs, {m['device']})")
        if report[arm]["constant_targets"]:
            print(f"  constant in this arm, unscorable: {report[arm]['constant_targets']}")
        print(f"  worst: {report[arm]['worst']}")
    (args.out / "emulator_report.json").write_text(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
