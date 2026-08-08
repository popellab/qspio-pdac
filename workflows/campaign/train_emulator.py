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

Two heads on one trunk. The species head is trained on the rows that produced
species. The status head is trained on every row, including the ones that did
not, and predicts which outcome theta had: admissible, rejected by the evolve
hook as not a diagnosable patient, or dead in the solver.

A failed row has no species, so it cannot train the regression. It is not
missing data though -- the fact that a theta was refused is itself a clean
observation about that theta, and dropping it threw away three quarters of the
campaign. Learning it buys two things. The trunk is shaped by the whole design
rather than by the surviving corner of it. And the diagnosis screen, which is a
hard discontinuous test inside the simulator, comes back as a smooth
differentiable function of theta, which is the form eq:elig asks selection to
take and the only form a gradient-based fit can use.

What the fit does with the status head is not settled here. This trains it and
reports how well it separates; wiring it into the population model is a
modelling decision, not a plumbing one.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

try:
    from qsp_hpc.cpp.batch_runner import STATUS_LABELS
except ImportError:
    # Report labels only, and the codes themselves come from the parquet either
    # way. qsp_hpc owns the codes because it writes them, but training needs
    # nothing else from it, so a corpus whose simulator is not the cluster runner
    # is not blocked from training on its own rows by a naming table.
    STATUS_LABELS: dict[int, str] = {}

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
# Weight on the status head's cross-entropy in the joint loss. Both terms are
# O(1) as normalised here -- MSE over standardised targets, CE over a handful of
# classes -- so 1.0 is parity rather than a tuned number, and it is a constant
# because a tuned one would need a held-out criterion that says which head
# matters more, which nothing here supplies.
CLS_WEIGHT = 1.0


def _make_net(P: int, K: int, C: int, hidden=HIDDEN, dropout: float = DROPOUT):
    """Shared trunk, one head for species and one for the status class."""
    import torch.nn as nn

    class Emulator(nn.Module):
        def __init__(self) -> None:
            super().__init__()
            layers, prev = [], P
            for i, h in enumerate(hidden):
                layers += [nn.Linear(prev, h), nn.SiLU()]
                if i < len(hidden) - 1:
                    layers += [nn.Dropout(dropout)]
                prev = h
            self.trunk = nn.Sequential(*layers)
            self.species = nn.Linear(prev, K)
            self.status = nn.Linear(prev, C)

        def forward(self, x):
            z = self.trunk(x)
            return self.species(z), self.status(z)

    return Emulator()


class Arm:
    """One arm's rows. Every row, not only the ones that produced species.

    ``has_y`` marks the rows the species head can be trained and scored on.
    ``cls`` is a contiguous class index over ``class_codes``, the status codes
    actually present -- contiguous because cross-entropy indexes into the head's
    outputs, and the raw codes are sparse.
    """

    def __init__(self, X, Y, has_y, cls, class_codes, params, targets, sample_index):
        self.X, self.Y, self.has_y, self.cls = X, Y, has_y, cls
        self.class_codes = class_codes
        self.params, self.targets = params, targets
        self.sample_index = sample_index

    @property
    def class_labels(self) -> list[str]:
        return [STATUS_LABELS.get(int(c), f"status_{int(c)}") for c in self.class_codes]


def load_arm(path: Path) -> Arm:
    """Reduced table -> :class:`Arm`, keeping failed and rejected rows."""
    df = pd.read_parquet(path)
    params = sorted(c for c in df.columns if c.startswith("param:"))
    targets = sorted(c for c in df.columns if c.startswith("sp:"))
    if not params or not targets:
        raise SystemExit(f"{path}: expected param: and sp: columns")

    status = df["status"].to_numpy().astype(int)
    Y = df[targets].to_numpy(dtype=np.float64)
    has_y = (status == 0) & np.isfinite(Y).all(axis=1)

    # A status-0 row whose species came back non-finite did not really succeed.
    # It keeps its reported status for the status head -- inventing a class for
    # it would assert a failure mode the simulator never reported -- but it
    # cannot train the species head.
    dropped_nan = int((status == 0).sum() - has_y.sum())
    if dropped_nan:
        print(f"  {dropped_nan} status-0 rows carried non-finite species; "
              f"species head skips them, status head keeps them")

    codes = np.unique(status)
    cls = np.searchsorted(codes, status)
    counts = {STATUS_LABELS.get(int(c), f"status_{int(c)}"): int((status == c).sum())
              for c in codes}
    print("  status: " + "  ".join(f"{k} {v}" for k, v in sorted(counts.items())))

    X = np.log(df[params].to_numpy(dtype=np.float64))
    # sample_index is the row's position in the shared theta pool. Every row is
    # kept now, so this no longer shifts, but it stays the join key: it is what
    # marks the scoring block and what a later join against the pool needs.
    idx = (df["sample_index"].to_numpy() if "sample_index" in df
           else np.arange(len(df)))
    return Arm(X, Y, has_y, cls, codes, [p[6:] for p in params],
               [t[3:] for t in targets], idx)


def _score(net, X, Y, idx, x_mu, x_sd, t_mu, t_sd, to, torch, scale=None,
           space="species"):
    """Per-species scores on ``idx``, in ``species`` space or in ``log`` space.

    Species space is what the number appears to promise, but these targets span
    ~13 decades, so its ss_tot is set by the largest patients and a handful of
    them decide the score. Log space is what the net optimises and what ``h_r``
    consumes, since h_r takes logs.

    ``shrinkage`` is ``sd(pred)/sd(true)``, and for this application it matters
    more than either R^2. The fit never reads one patient: it compares cohort
    statistics over a cloud, and emulator error averages out of a cohort median
    by sqrt(N) while a regression's tendency to predict a narrower cloud than
    truth does not average out at all. That bias lands directly on omega, which
    is the quantity the population fit exists to estimate.
    """
    if not len(idx):
        return None
    with torch.no_grad():
        t = net(to((X[idx] - x_mu) / x_sd))[0].cpu().numpy() * t_sd + t_mu
    if space == "log":
        # The same floor training used, not a second one: scoring on targets the
        # net was never fitted to would compare against a curve nobody trained.
        pred, true = t, np.log(np.maximum(Y[idx], FLOOR_FRAC * scale))
    else:
        pred, true = np.exp(t), Y[idx]
    resid = pred - true
    ss_res = (resid ** 2).sum(0)
    ss_tot = ((true - true.mean(0)) ** 2).sum(0)
    # A species with no variance has no R^2, and dividing anyway turns "constant"
    # into a huge negative number that reads as catastrophic failure.
    scale_ref = np.maximum(np.abs(true).max(0), 1e-30)
    degenerate = ss_tot <= (1e-12 * len(true)) * scale_ref ** 2
    sd_true = true.std(0)
    return {
        "r2": np.where(degenerate, np.nan,
                       1.0 - ss_res / np.where(degenerate, 1.0, ss_tot)),
        "resid_sd": resid.std(0),
        "degenerate": degenerate,
        "shrinkage": np.where(degenerate | (sd_true <= 0), np.nan,
                              pred.std(0) / np.where(sd_true > 0, sd_true, 1.0)),
    }


def _status_scores(net, X, cls, idx, n_class, x_mu, x_sd, to, torch):
    """Status-head scores on ``idx``: accuracy, balanced accuracy, confusion.

    Balanced accuracy beside plain accuracy because the classes are far from
    even -- a net that called every row "rejected" would score well on one and
    at chance on the other, and only the second says it learned anything.
    """
    if not len(idx):
        return None
    with torch.no_grad():
        pred = net(to((X[idx] - x_mu) / x_sd))[1].argmax(1).cpu().numpy()
    true = cls[idx]
    conf = np.zeros((n_class, n_class), dtype=int)
    np.add.at(conf, (true, pred), 1)
    support = conf.sum(1)
    recall = np.divide(np.diag(conf), support, out=np.full(n_class, np.nan),
                       where=support > 0)
    return {
        "accuracy": float((pred == true).mean()),
        "balanced_accuracy": (float(np.nanmean(recall))
                              if np.isfinite(recall).any() else None),
        "recall_per_class": [None if not np.isfinite(r) else float(r) for r in recall],
        "support_per_class": support.tolist(),
        "confusion": conf.tolist(),
    }


def train(arm: Arm, seed: int = 0, score_i=None, cls_weight: float = CLS_WEIGHT,
          stop_on: str = "joint", *, lr: float = LR,
          weight_decay: float = WEIGHT_DECAY, dropout: float = DROPOUT,
          hidden=HIDDEN, patience: int = PATIENCE, max_epochs: int = EPOCHS,
          subsample: float = 1.0, species_weight: float = 1.0,
          spread_weight: float = 0.0, hr_L=None, hr_weight: float = 1.0):
    """Fit both heads. ``stop_on`` picks what early stopping watches.

    ``joint`` is the whole objective. ``species`` watches the MSE alone, which
    matters because cross-entropy converges long before the regression does: once
    it flattens, the joint validation loss stops improving and PATIENCE fires
    while the species head is still descending. The CE stays in the gradient
    either way -- this chooses the stopping rule, not the objective.

    ``spread_weight`` penalises predicting a narrower cloud than the truth.
    Under MSE alone the optimum shrinks: sd(pred)/sd(true) lands at the
    correlation, measured here at 0.91, and the population fit reads that
    shortfall as omega. Post-hoc rescaling can only slide along the
    error-against-spread frontier and a penalty during training was meant to
    move it. Measured not to: at weight 1 it adds more error variance than
    predicted variance, at species and readout level both. Kept, defaulting off,
    so the negative result stays reproducible.

    ``hr_L`` is the Cholesky factor of the metric ``h_r`` induces on species
    error, from ``hr_metric.py``. Under it the loss scores the differential error
    a ratio propagates and discounts the common error a ratio cancels, which
    plain MSE weights alike. ``hr_weight`` blends the two, since a species in no
    readout is invisible to the metric and the corpus grows.
    """
    import torch

    if stop_on not in ("joint", "species", "status"):
        raise ValueError(
            f"stop_on must be 'joint', 'species' or 'status', got {stop_on!r}")

    X, Y, has_y, cls = arm.X, arm.Y, arm.has_y, arm.cls
    device = ("cuda" if torch.cuda.is_available()
              else "mps" if torch.backends.mps.is_available() else "cpu")
    N, P = X.shape
    K = Y.shape[1]
    C = len(arm.class_codes)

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

    # Subsampling shrinks only the training set. val, test and the scoring block
    # stay whole, so every point on the curve is scored against the same rows and
    # the curve measures data volume rather than a moving evaluation. It cuts
    # rows of every status together, which is what a smaller campaign would have
    # produced -- dropping only the species rows would answer a question nobody
    # can act on, since you cannot buy survivors without buying failures.
    if subsample < 1.0:
        if not 0.0 < subsample <= 1.0:
            raise ValueError(f"subsample must be in (0, 1], got {subsample}")
        keep = np.random.default_rng(SPLIT_SEED + 1000 + seed).permutation(len(tr_i))
        tr_i = tr_i[keep[:max(1, int(subsample * len(tr_i)))]]

    # Log, not asinh. asinh was chosen to stay smooth through zero, but no species
    # here is zero: V_T.CD8_vic, the one it was chosen for, has a p75 of 8.7e3 in
    # the baseline arm. What asinh costs is real: sinh is unbounded below, so the
    # surrogate emits negative cell counts for about a quarter of patients and
    # every readout that takes a log of them returns NaN. exp is positive by
    # construction. It also weights relative rather than absolute error, which is
    # what the cohort statistics are computed from.
    #
    # Computed after the split and on TRAINING rows only. This positions the log
    # floor, so taking it over the scoring block would let held-out data set the
    # transform the model is later scored under. The effect is small -- the floor
    # sits nine decades down -- but it is a leak with no reason to keep it.
    tr_y = tr_i[has_y[tr_i]]
    if not len(tr_y):
        raise SystemExit("no training row produced species; nothing to regress on")
    scale = np.maximum(np.percentile(np.abs(Y[tr_y]), 75, axis=0), 1e-30)
    T = np.full_like(Y, np.nan)
    T[has_y] = np.log(np.maximum(Y[has_y], FLOOR_FRAC * scale))

    # theta statistics over every training row: the trunk now sees all of them,
    # so standardising to the surviving corner would leave the rejected region
    # off-centre in exactly the inputs the status head has to separate.
    x_mu, x_sd = X[tr_i].mean(0), X[tr_i].std(0) + 1e-12
    t_mu, t_sd = T[tr_y].mean(0), T[tr_y].std(0) + 1e-12
    to = lambda A: torch.tensor(A, dtype=torch.float32, device=device)  # noqa: E731
    toi = lambda A: torch.tensor(A, dtype=torch.long, device=device)  # noqa: E731

    def prep(i):
        """Standardised inputs, targets, the has-species mask, and classes."""
        m = has_y[i]
        Tn = np.zeros((len(i), K))
        Tn[m] = (T[i][m] - t_mu) / t_sd
        return to((X[i] - x_mu) / x_sd), to(Tn), to(m.astype(np.float32)), toi(cls[i])

    Xtr, Ttr, Mtr, Ctr = prep(tr_i)
    Xva, Tva, Mva, Cva = prep(val_i)

    # Checked against this arm's own width, not assumed: the metric is indexed by
    # target and a factor built for another arm has no symptom beyond a number.
    L = None
    if hr_L is not None:
        if np.shape(hr_L) != (K, K):
            raise ValueError(
                f"hr_L is {np.shape(hr_L)}, expected {(K, K)} for this arm's targets")
        L = to(np.asarray(hr_L, dtype=np.float32))

    torch.manual_seed(seed)
    net = _make_net(P, K, C, hidden=hidden, dropout=dropout).to(device)
    opt = torch.optim.AdamW(net.parameters(), lr=lr, weight_decay=weight_decay)
    ce = torch.nn.CrossEntropyLoss()

    def _spread(y_hat, t, m, n):
        """``mean_q [ log( sd(pred_q) / sd(true_q) ) ]^2`` over the masked rows.

        Scale-free, so it reads the same in standardised units as in the log
        species the shrinkage is measured in, and symmetric, so over-dispersing
        costs what under-dispersing costs. Variances are mask-weighted rather
        than indexed, for the same reason the MSE is.

        A species with no spread in the batch has no ratio to match and is
        dropped; keeping it would drive the penalty on noise.
        """
        w = m[:, None]
        mu_h = (y_hat * w).sum(0) / n
        mu_t = (t * w).sum(0) / n
        v_h = (((y_hat - mu_h) ** 2) * w).sum(0) / n
        v_t = (((t - mu_t) ** 2) * w).sum(0) / n
        live = v_t > 1e-8
        if not bool(live.any()):
            return y_hat.sum() * 0.0
        r = 0.5 * (torch.log(v_h[live] + 1e-12) - torch.log(v_t[live]))
        return (r ** 2).mean()

    def loss(x, t, m, c):
        """MSE over rows that have species, plus CE over all of them.

        The mask multiplies rather than indexes so a batch with no surviving row
        contributes zero to the species term instead of a nan that would poison
        every weight in the trunk.

        Returns ``(objective, mse, ce, spread)``. Zeroing one weight leaves that
        head's parameters without gradient, which is how ``--heads separate``
        trains two independent nets through one code path rather than a second
        one.
        """
        y_hat, c_hat = net(x)
        n = m.sum()
        nc = torch.clamp(n, min=1.0)
        d = y_hat - t
        mse = ((d ** 2).mean(1) * m).sum() / nc
        cel = ce(c_hat, c)
        # Two rows cannot carry a variance ratio, and the species rows are only
        # about a fifth of a batch, so the guard fires on real batches.
        spread = (_spread(y_hat, t, m, nc) if spread_weight and n > 8
                  else y_hat.sum() * 0.0)
        # h_r's own metric on the same residual. Trace-normalised when it was
        # built, so it sits at the scale of the MSE it is blended with.
        species = mse if L is None else (
            (1.0 - hr_weight) * mse
            + hr_weight * (((d @ L) ** 2).mean(1) * m).sum() / nc)
        obj = species_weight * species + cls_weight * cel + spread_weight * spread
        return obj, mse, cel, spread

    best, best_state, bad, epochs_run = np.inf, None, 0, 0
    for ep in range(max_epochs):
        epochs_run = ep + 1
        net.train()
        idx = torch.randperm(len(Xtr), device=device)
        for b in range(0, len(idx), BATCH):
            j = idx[b:b + BATCH]
            opt.zero_grad()
            loss(Xtr[j], Ttr[j], Mtr[j], Ctr[j])[0].backward()
            opt.step()
        net.eval()
        with torch.no_grad():
            v_joint, v_mse, v_ce, v_sp = (float(x) for x in loss(Xva, Tva, Mva, Cva))
            # "species" watches the MSE alone even when the spread term is on:
            # the two trade against each other, so a rule reading only one half
            # would stop on whichever half happened to be improving.
            v = {"joint": v_joint, "species": v_mse, "status": v_ce}[stop_on]
        if v < best - 1e-6:
            best, bad = v, 0
            best_state = {k: t.detach().cpu().clone() for k, t in net.state_dict().items()}
        else:
            bad += 1
            if bad >= patience:
                break
    net.load_state_dict({k: v.to(device) for k, v in best_state.items()})

    score_i = None if score_i is None else np.asarray(score_i, dtype=int)
    args = (net, X, Y, None, x_mu, x_sd, t_mu, t_sd, to, torch)
    # Scored only over rows that have species; the status head is scored on all
    # of them, which is the whole point of keeping the failures.
    sp_split = _score(*args[:3], test_i[has_y[test_i]], *args[4:], scale=scale)
    sp_score = (_score(*args[:3], score_i[has_y[score_i]], *args[4:], scale=scale)
                if score_i is not None and len(score_i) else None)

    # Same rows, same net, log space. Not a second model: a second reading of the
    # one that was fitted, in the units it was fitted in.
    log_i = (test_i[has_y[test_i]] if score_i is None or not len(score_i)
             else score_i[has_y[score_i]])
    lg = _score(*args[:3], log_i, *args[4:], scale=scale, space="log")

    r2_split, degen_split = sp_split["r2"], sp_split["degenerate"]
    sd_split = sp_split["resid_sd"]
    r2_score = None if sp_score is None else sp_score["r2"]
    sd_score = None if sp_score is None else sp_score["resid_sd"]
    degen_score = None if sp_score is None else sp_score["degenerate"]
    r2_log, degen_log = lg["r2"], lg["degenerate"]

    sargs = (net, X, cls, None, C, x_mu, x_sd, to, torch)
    cls_split = _status_scores(*sargs[:3], test_i, *sargs[4:])
    cls_score = (_status_scores(*sargs[:3], score_i, *sargs[4:])
                 if score_i is not None and len(score_i) else None)

    # The independent draw is the reported number when there is one. The split is
    # kept beside it, never in place of it.
    r2 = r2_split if r2_score is None else r2_score
    return net, {
        "device": device, "epochs": epochs_run, "n_train": len(tr_i),
        "n_train_species": len(tr_y),
        "cls_weight": cls_weight, "species_weight": species_weight,
        "spread_weight": spread_weight, "stop_on": stop_on,
        "n_val": len(val_i), "n_test": len(test_i),
        "n_score": 0 if score_i is None else len(score_i),
        "n_score_species": (0 if score_i is None
                            else int(has_y[score_i].sum())),
        "x_mu": x_mu, "x_sd": x_sd, "t_mu": t_mu, "t_sd": t_sd, "scale": scale,
        "r2": r2,
        "resid_sd": sd_split if r2_score is None else sd_score,
        "degenerate": degen_split if r2_score is None else degen_score,
        "r2_split": r2_split, "r2_score": r2_score,
        "r2_log": r2_log, "degenerate_log": degen_log,
        "shrinkage_log": lg["shrinkage"], "resid_sd_log": lg["resid_sd"],
        "lr": lr, "weight_decay": weight_decay, "dropout": dropout,
        "hidden": list(hidden), "patience": patience, "subsample": subsample,
        "status": cls_split if cls_score is None else cls_score,
        "status_split": cls_split, "status_score": cls_score,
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
    ap.add_argument("--cls-weight", type=float, default=CLS_WEIGHT,
                    help="weight on the status head's cross-entropy; 0 trains "
                         "the species head alone")
    ap.add_argument("--spread-weight", type=float, default=0.0,
                    help="weight on [log sd(pred)/sd(true)]^2. MSE alone shrinks "
                         "the predicted cloud to sd(true)*corr, and the "
                         "population fit reads that shortfall as omega.")
    ap.add_argument("--hr-metric", type=Path, default=None,
                    help="hr_metric.npz. Scores the species residual under the "
                         "metric h_r induces, so the differential error a ratio "
                         "propagates outweighs the common error it cancels.")
    ap.add_argument("--hr-weight", type=float, default=1.0,
                    help="blend of the h_r metric against plain MSE, 0 to 1")
    ap.add_argument("--heads", choices=("shared", "separate"), default="shared",
                    help="one trunk serving both heads, or two independent nets")
    ap.add_argument("--stop-on", choices=("joint", "species", "status"),
                    default="joint",
                    help="what early stopping watches")
    ap.add_argument("--lr", type=float, default=LR)
    ap.add_argument("--weight-decay", type=float, default=WEIGHT_DECAY)
    ap.add_argument("--dropout", type=float, default=DROPOUT)
    ap.add_argument("--hidden", default=",".join(map(str, HIDDEN)),
                    help="comma-separated trunk widths")
    ap.add_argument("--patience", type=int, default=PATIENCE)
    ap.add_argument("--max-epochs", type=int, default=EPOCHS)
    ap.add_argument("--subsample", type=float, default=1.0,
                    help="fraction of TRAINING rows to keep; val/test/scoring "
                         "stay whole so the curve measures data volume")
    ap.add_argument("--tag", default=None,
                    help="label recorded in the report; identifies a sweep cell")
    ap.add_argument("--arms", default=None,
                    help="comma-separated subset to train. The arms are "
                         "independent -- separate nets, separate parquets, and "
                         "h_r's cross-arm contrast is not expressible in a "
                         "per-arm loss anyway -- so one job per arm is the same "
                         "computation at a fifth of the wall clock. Each writes "
                         "its own checkpoint and its own report shard.")
    args = ap.parse_args()
    hidden = tuple(int(h) for h in args.hidden.split(",") if h.strip())

    # Opened once, not per arm. A missing key means the metric was built against
    # a different arm set, which is worth failing on rather than training five
    # nets under four of them.
    hr_npz = None
    if args.hr_metric:
        if not 0.0 <= args.hr_weight <= 1.0:
            raise SystemExit(f"--hr-weight must be in [0, 1], got {args.hr_weight}")
        hr_npz = np.load(args.hr_metric)
        print(f"h_r metric from {args.hr_metric} at weight {args.hr_weight}")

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
    every = sorted(args.train_dir.glob("train_*.parquet"))
    paths = every
    if args.arms:
        want = [a.strip() for a in args.arms.split(",") if a.strip()]
        by_arm = {q.stem[len("train_"):]: q for q in every}
        missing = [a for a in want if a not in by_arm]
        if missing:
            raise SystemExit(
                f"--arms names {missing}, absent from {args.train_dir}. "
                f"It holds {sorted(by_arm)}")
        paths = [by_arm[a] for a in want]
        print(f"training {len(paths)} of {len(every)} arms: {', '.join(want)}")
    for path in paths:
        arm = path.stem[len("train_"):]
        print(f"\n=== {arm}")
        arm_data = load_arm(path)
        params, targets = arm_data.params, arm_data.targets
        sample_index = arm_data.sample_index
        print(f"  {arm_data.X.shape[0]} rows ({int(arm_data.has_y.sum())} with species), "
              f"{arm_data.X.shape[1]} params -> {len(targets)} targets, "
              f"{len(arm_data.class_codes)} status classes")
        # Rows at or past n_design are the scoring block, drawn iid from the same
        # law rather than carved out of the design. Absent n_design the campaign
        # predates the block and the split is all there is; say so rather than
        # silently reporting a different number under the same name.
        score_i = (np.flatnonzero(sample_index >= n_design)
                   if n_design is not None else None)
        if score_i is not None and not len(score_i):
            raise SystemExit(
                f"{path}: pool_meta says n_design={n_design} but no row past it is "
                f"present. The scoring block never ran, or the parquet is from an "
                f"older pool.")
        hr_L = None
        if args.hr_metric:
            # Keyed by arm and ordered by target, so it is looked up rather than
            # positioned; a metric built against a different target list is the
            # failure this indexing exists to make impossible.
            hr_L = np.asarray(hr_npz[f"L_{arm}"], dtype=np.float64)
        common = dict(seed=args.seed, score_i=score_i, lr=args.lr,
                      weight_decay=args.weight_decay, dropout=args.dropout,
                      hidden=hidden, patience=args.patience,
                      max_epochs=args.max_epochs, subsample=args.subsample)
        if args.heads == "separate":
            # Two independent nets, each with its own trunk, its own optimiser
            # and its own early stopping. One shared trunk under a joint stopping
            # rule made the cross-entropy decide when the regression stopped: CE
            # converges first, flattens, and the species head was still
            # descending when PATIENCE fired. Separating the trunks alone would
            # not fix that -- the stopping rule is the coupling -- so they are
            # separated too.
            net, m = train(arm_data, cls_weight=0.0, species_weight=1.0,
                           spread_weight=args.spread_weight,
                           hr_L=hr_L, hr_weight=args.hr_weight,
                           stop_on="species", **common)
            # No spread term on the status net: it has no species head to
            # disperse, and the term would be computed on an output nothing reads.
            snet, sm = train(arm_data, cls_weight=1.0, species_weight=0.0,
                             stop_on="status", **common)
            # Each net's other head never saw a gradient, so keep only the half
            # of each that was trained. The status net's trunk goes under its own
            # prefix: the two trunks are different weights now, and writing one
            # over the other would ship a species head reading a trunk that was
            # fitted to classify.
            sd = {k: v for k, v in net.state_dict().items()
                  if not k.startswith("status.")}
            for k, v in snet.state_dict().items():
                if k.startswith("status."):
                    sd[k] = v
                elif k.startswith("trunk."):
                    sd["status_" + k] = v
            m["status"] = sm["status"]
            m["status_split"], m["status_score"] = sm["status_split"], sm["status_score"]
            m["epochs_status"] = sm["epochs"]
        else:
            net, m = train(arm_data, cls_weight=args.cls_weight,
                           spread_weight=args.spread_weight,
                           hr_L=hr_L, hr_weight=args.hr_weight,
                           stop_on=args.stop_on, **common)
            sd = net.state_dict()
            m["epochs_status"] = m["epochs"]
        torch.save(
            {"state_dict": sd, "hidden": list(hidden), "heads": args.heads,
             "param_names": params, "target_names": targets,
             # Recorded, not assumed: a checkpoint read back under the wrong
             # inverse returns plausible numbers and nothing catches it. The
             # status head's classes go the same way -- an index means nothing
             # without the codes it was built from, and they vary by arm.
             "transform": TRANSFORM,
             "status_codes": arm_data.class_codes.tolist(),
             "status_labels": arm_data.class_labels,
             **{k: m[k] for k in ("x_mu", "x_sd", "t_mu", "t_sd", "scale")}},
            args.out / f"emulator_{arm}.pt",
        )
        live = ~m["degenerate"]
        order = np.argsort(np.where(live, m["r2"], np.inf))
        report[arm] = {
            "n_train": m["n_train"], "n_train_species": m["n_train_species"],
            "n_test": m["n_test"], "epochs": m["epochs"],
            "device": m["device"], "n_scored": int(live.sum()),
            "constant_targets": [targets[i] for i in np.flatnonzero(m["degenerate"])],
            "scored_on": m["scored_on"], "n_score": m["n_score"],
            "n_score_species": m["n_score_species"],
            "cls_weight": m["cls_weight"], "spread_weight": m["spread_weight"],
            "hr_metric": None if not args.hr_metric else str(args.hr_metric),
            "hr_weight": args.hr_weight if args.hr_metric else None,
            "stop_on": m["stop_on"],
            "heads": args.heads, "epochs_status": m["epochs_status"],
            "tag": args.tag, "seed": args.seed,
            **{k: m[k] for k in ("lr", "weight_decay", "dropout", "hidden",
                                 "patience", "subsample")},
            # Log space is the sweep's ranking metric: species-space R2 is
            # decided by a few of the largest patients, so it moves for reasons
            # that have nothing to do with the configuration under test.
            "r2_log_median": (float(np.nanmedian(m["r2_log"][~m["degenerate_log"]]))
                              if (~m["degenerate_log"]).any() else None),
            "r2_log_frac_pos": (float(np.nanmean(m["r2_log"][~m["degenerate_log"]] > 0))
                                if (~m["degenerate_log"]).any() else None),
            # sd(pred)/sd(true) in log space. 1.0 is right; below 1 means the
            # predicted cloud is narrower than the real one, which biases omega.
            "shrinkage_median": (float(np.nanmedian(m["shrinkage_log"]))
                                 if np.isfinite(m["shrinkage_log"]).any() else None),
            "resid_sd_log_median": (float(np.nanmedian(m["resid_sd_log"]))
                                    if np.isfinite(m["resid_sd_log"]).any() else None),
            "status_labels": arm_data.class_labels,
            "status": m["status"], "status_split": m["status_split"],
            "r2_split_median": (float(np.nanmedian(m["r2_split"][np.isfinite(m["r2_split"])]))
                                if np.isfinite(m["r2_split"]).any() else None),
            "r2_median": float(np.nanmedian(m["r2"])) if live.any() else None,
            "r2_min": float(np.nanmin(m["r2"])) if live.any() else None,
            "worst": [targets[i] for i in order[: min(3, int(live.sum()))]],
        }
        if m["r2_score"] is not None:
            sp, sc = m["r2_split"], m["r2_score"]
            ok = np.isfinite(sp) & np.isfinite(sc)
            # Report the two numbers and their difference, without naming which
            # one is optimistic. The draft's expectation is that the split reads
            # high, but that is a claim about this design and this net, and it is
            # what these two numbers are here to test rather than to assume.
            print(f"  scored on an independent draw "
                  f"({m['n_score_species']} of {m['n_score']} rows have species). "
                  f"Species R2 median {np.nanmedian(sc[ok]):.4f} here against "
                  f"{np.nanmedian(sp[ok]):.4f} on a split of the design.")
        print(f"  held-out R2  median {report[arm]['r2_median']:.4f}  "
              f"min {report[arm]['r2_min']:.4f}  over {int(live.sum())}/{len(targets)} "
              f"targets  ({m['epochs']} epochs, {m['device']})")
        if report[arm]["r2_log_median"] is not None:
            print(f"  log-space R2 median {report[arm]['r2_log_median']:.4f}  "
                  f"({report[arm]['r2_log_frac_pos']:.0%} of targets above zero)")
        if report[arm]["r2_median"] is not None and report[arm]["r2_median"] < 0:
            print("  R2 median below zero: the species head is worse than "
                  "predicting the mean. Too few rows for the input dimension, or "
                  "a design the net cannot fit. Do not read the split gap above "
                  "as informative while this holds.")
        s = m["status"]
        if s is not None:
            per = "  ".join(
                f"{lab} {r:.2f}({n})" if r is not None else f"{lab} -({n})"
                for lab, r, n in zip(arm_data.class_labels, s["recall_per_class"],
                                     s["support_per_class"]))
            ba = s["balanced_accuracy"]
            ba_s = "n/a" if ba is None else f"{ba:.3f}"
            print(f"  status head  accuracy {s['accuracy']:.3f}  balanced {ba_s}")
            print(f"    recall per class: {per}")
        if report[arm]["constant_targets"]:
            print(f"  constant in this arm, unscorable: {report[arm]['constant_targets']}")
        print(f"  worst: {report[arm]['worst']}")
        # Per arm, and written as each finishes. Concurrent jobs sharing an
        # --out must not write one filename, and a shard apiece also means a
        # crashed arm costs only itself.
        (args.out / f"emulator_report_{arm}.json").write_text(
            json.dumps({arm: report[arm]}, indent=2))

    # The merged report only when this run covered the whole set, so it never
    # claims to describe arms it did not train. Shards are the source otherwise.
    if len(paths) == len(every):
        (args.out / "emulator_report.json").write_text(json.dumps(report, indent=2))
    else:
        print(f"\nwrote {len(paths)} report shards; emulator_report.json is not "
              f"written for a subset. Merge the shards or glob them.")


if __name__ == "__main__":
    main()
