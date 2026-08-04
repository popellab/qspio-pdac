#!/usr/bin/env python
"""theta -> species surrogate, one shared-trunk net per arm. Runs on the cluster.

Same contract as ``workflows/nn_emulator.py`` -- same trunk, same seed-0 split,
same error-budget definitions -- with the target moved from observables to
species. That move is the point: eq:disc puts ``beta`` between ``g`` and ``h_r``,
so a surrogate that emits ``h_r(y)`` cannot express it, and ``h_r`` has to
compose on our side from species the surrogate emits.

Species, not log species. ``h_r`` consumes raw values (it forms ratios and sums)
and eq:disc scales them by ``e^beta``, so the net learns ``asinh(x / scale)`` and
inverts with ``x = scale * sinh(y)``: smooth through zero, which matters because
``V_T.CD8_vic`` is ~0 outside the urelumab arm, and tame in the tails.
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
    return X, Y[keep], [p[6:] for p in params], [t[3:] for t in targets]


def train(X: np.ndarray, Y: np.ndarray, seed: int = 0):
    import torch

    device = ("cuda" if torch.cuda.is_available()
              else "mps" if torch.backends.mps.is_available() else "cpu")
    N, P = X.shape
    K = Y.shape[1]

    # asinh with a robust per-species scale: smooth through zero, tames the tail.
    scale = np.maximum(np.percentile(np.abs(Y), 75, axis=0), 1e-30)
    T = np.arcsinh(Y / scale)

    rng = np.random.default_rng(SPLIT_SEED)
    perm = rng.permutation(N)
    n_test = int(TEST_FRAC * N)
    n_val = int(VAL_FRAC * N)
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

    # Held-out test, scored in species space so the number means what it says.
    with torch.no_grad():
        pred_t = net(to((X[test_i] - x_mu) / x_sd)).cpu().numpy() * t_sd + t_mu
    pred = scale * np.sinh(pred_t)
    true = Y[test_i]
    resid = pred - true
    ss_res = (resid ** 2).sum(0)
    ss_tot = ((true - true.mean(0)) ** 2).sum(0)
    # A species with no variance has no R^2, and dividing anyway turns "constant"
    # into a huge negative number that reads as catastrophic failure. This is not
    # hypothetical: V_T.CD8_vic is fed solely by urelumab-gated TLA egress, so it
    # is identically zero in four of the five arms.
    scale_ref = np.maximum(np.abs(true).max(0), 1e-30)
    degenerate = ss_tot <= (1e-12 * len(true)) * scale_ref ** 2
    r2 = np.where(degenerate, np.nan, 1.0 - ss_res / np.where(degenerate, 1.0, ss_tot))

    return net, {
        "device": device, "epochs": epochs_run, "n_train": len(tr_i),
        "n_val": len(val_i), "n_test": len(test_i),
        "x_mu": x_mu, "x_sd": x_sd, "t_mu": t_mu, "t_sd": t_sd, "scale": scale,
        "r2": r2, "resid_sd": resid.std(0), "degenerate": degenerate,
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--train-dir", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    import torch

    args.out.mkdir(parents=True, exist_ok=True)
    report = {}
    for path in sorted(args.train_dir.glob("train_*.parquet")):
        arm = path.stem[len("train_"):]
        print(f"\n=== {arm}")
        X, Y, params, targets = load_arm(path)
        print(f"  {X.shape[0]} usable rows, {X.shape[1]} params -> {Y.shape[1]} targets")
        net, m = train(X, Y, seed=args.seed)
        torch.save(
            {"state_dict": net.state_dict(), "hidden": list(HIDDEN),
             "param_names": params, "target_names": targets,
             **{k: m[k] for k in ("x_mu", "x_sd", "t_mu", "t_sd", "scale")}},
            args.out / f"emulator_{arm}.pt",
        )
        live = ~m["degenerate"]
        order = np.argsort(np.where(live, m["r2"], np.inf))
        report[arm] = {
            "n_train": m["n_train"], "n_test": m["n_test"], "epochs": m["epochs"],
            "device": m["device"], "n_scored": int(live.sum()),
            "constant_targets": [targets[i] for i in np.flatnonzero(m["degenerate"])],
            "r2_median": float(np.nanmedian(m["r2"])) if live.any() else None,
            "r2_min": float(np.nanmin(m["r2"])) if live.any() else None,
            "worst": [targets[i] for i in order[: min(3, int(live.sum()))]],
        }
        print(f"  held-out R2  median {report[arm]['r2_median']:.4f}  "
              f"min {report[arm]['r2_min']:.4f}  over {int(live.sum())}/{len(targets)} "
              f"targets  ({m['epochs']} epochs, {m['device']})")
        if report[arm]["constant_targets"]:
            print(f"  constant in this arm, unscorable: {report[arm]['constant_targets']}")
        print(f"  worst: {report[arm]['worst']}")
    (args.out / "emulator_report.json").write_text(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
