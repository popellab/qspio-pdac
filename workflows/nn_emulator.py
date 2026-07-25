"""Neural-network θ→observable surrogate, the same contract as ``emulator.py``.

Same job as the GBM path (``workflows/emulator.py``): map ``log θ → asinh(obs/scale)``
per scenario so the hierarchical fit can summarise cohorts at every target's real
published ``n`` without running the C++ simulator per patient. Same pools, same
observable map, same asinh transform, same seed-0 held-out split, same error-budget
definitions. Only the regressor differs.

Why a network. The simulator is a smooth deterministic map from 271 log-parameters,
and per-observable trees are a poor fit for that: they axis-align, they cannot share
structure across the 49 correlated outputs, and they extrapolate as constants. On the
current pools a single shared-trunk MLP reaches held-out R² ≈ 0.98 against the GBM's
≈ 0.87, a 3.4x smaller residual SD, at ~30 s per scenario.

The other reason is the population fit downstream. Sampling φ with NUTS needs
gradients of the whole ``φ → cohort quantiles`` map, and only a differentiable
emulator supplies them; a tree ensemble forces a gradient-free sampler, which does
not work at this dimension. See ``qsp-inference/docs/population-inference-tractable.md``
§*Common random numbers make it differentiable*.

Honest split: a validation slice is carved out of the TRAINING rows for early
stopping, so the held-out test set is untouched and its residual SD stays directly
comparable to the GBM budget.
"""

from __future__ import annotations

import datetime as _dt
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from workflows.emulator import (
    resolve_current_pools,
    scenario_observable_map,
    within_cohort_from_omega,
)

# Architecture and schedule. Deliberately unremarkable: the map is smooth and the
# pools are large, so capacity is not the binding constraint and a bigger net buys
# nothing measurable.
HIDDEN = (512, 512, 256)
DROPOUT = 0.05
EPOCHS, BATCH, PATIENCE = 300, 512, 25
LR, WEIGHT_DECAY = 2e-3, 1e-4
TEST_FRAC, VAL_FRAC = 0.1, 0.1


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


@dataclass
class NNScenarioEmulator:
    """Per-scenario NN surrogate + its approximation-error budget.

    Field-for-field the same contract as ``emulator.ScenarioEmulator`` so consumers
    can hold either. ``predict`` returns RAW (untransformed) observables; all error
    arrays are in asinh space and aligned to ``obs_names``.
    """

    scenario: str
    param_names: list
    obs_names: list
    asinh_scale: np.ndarray
    state_dict: dict            # torch weights, kept as tensors for round-tripping
    x_mean: np.ndarray          # log-θ standardisation, fit on training rows only
    x_std: np.ndarray
    y_mean: np.ndarray          # asinh-space standardisation
    y_std: np.ndarray
    resid_sd: np.ndarray
    within_cohort: np.ndarray
    r2: np.ndarray
    sample_size: np.ndarray
    center_only: np.ndarray
    omega_supported_frac: float
    sd_pool: np.ndarray
    _net: object = None         # rebuilt lazily on first predict

    @property
    def resid_over_within(self) -> np.ndarray:
        return self.resid_sd / self.within_cohort

    @property
    def iqr_inflation(self) -> np.ndarray:
        """Fractional IQR inflation the surrogate injects, √(1+(r/w)²)−1."""
        return np.sqrt(1.0 + self.resid_over_within ** 2) - 1.0

    def _ensure_net(self):
        import torch
        if self._net is None:
            net = _make_net(len(self.param_names), len(self.obs_names))
            net.load_state_dict({k: torch.as_tensor(v)
                                 for k, v in self.state_dict.items()})
            net.eval()
            self._net = net
        return self._net

    def _reindex(self, log_theta: np.ndarray, param_names) -> np.ndarray:
        if list(param_names) == list(self.param_names):
            return np.asarray(log_theta, dtype=np.float64)
        pos = {n: i for i, n in enumerate(param_names)}
        missing = [n for n in self.param_names if n not in pos]
        if missing:
            raise KeyError(
                f"nn_emulator[{self.scenario}] needs params not supplied: "
                f"{missing[:5]}{'…' if len(missing) > 5 else ''}"
            )
        return np.asarray(log_theta, dtype=np.float64)[:, [pos[n] for n in self.param_names]]

    def predict_asinh(self, log_theta: np.ndarray, param_names=None) -> np.ndarray:
        """log θ (rows) → observables in ASINH space, (n_rows, n_obs)."""
        import torch
        X = self._reindex(log_theta, param_names or self.param_names)
        net = self._ensure_net()
        with torch.no_grad():
            z = torch.tensor((X - self.x_mean) / self.x_std, dtype=torch.float32)
            return net(z).numpy() * self.y_std + self.y_mean

    def predict(self, log_theta: np.ndarray, param_names=None) -> np.ndarray:
        """log θ (rows) → observables in RAW space, (n_rows, n_obs).

        No noise injected: the surrogate is deterministic and its approximation
        error is reported (not added) via the budget, exactly as in the GBM path.
        """
        return self.asinh_scale[None, :] * np.sinh(
            self.predict_asinh(log_theta, param_names)
        )


def build_nn_scenario_emulator(
    scenario: str,
    pool_path: str,
    cal_dirs,
    cross_dirs,
    *,
    default_n: int = 100,
    omega: np.ndarray | None = None,
    seed: int = 0,
    verbose: bool = True,
) -> NNScenarioEmulator:
    """Fit one scenario's NN surrogate on ``pool_path`` and measure its budget."""
    import torch
    import torch.nn as nn
    from sklearn.metrics import r2_score

    torch.manual_seed(seed)
    device = ("mps" if torch.backends.mps.is_available()
              else "cuda" if torch.cuda.is_available() else "cpu")

    df = pd.read_parquet(pool_path)
    pcols = [c for c in df.columns if c.startswith("param:")]
    pnames = [c[len("param:"):] for c in pcols]

    omap = scenario_observable_map(scenario, cal_dirs, cross_dirs, default_n=default_n)
    ts_all = [f"ts:{tid}" for tid in omap["test_statistic_id"]]
    missing = [c for c in ts_all if c not in df.columns]
    if missing:
        raise ValueError(
            f"{scenario}: pool is missing {len(missing)} of the {len(ts_all)} "
            f"observables this scenario derives (e.g. {missing[:5]}). The pool was "
            f"simulated from a different calibration-target set — re-simulate."
        )
    keep_pos = [j for j in range(len(ts_all)) if not bool(omap.iloc[j]["is_cross"])]
    onames = [omap.iloc[j]["test_statistic_id"] for j in keep_pos]
    sample_size = np.array([int(omap.iloc[j]["sample_size"]) for j in keep_pos], dtype=int)
    center_only = np.array([bool(omap.iloc[j]["center_only"]) for j in keep_pos], dtype=bool)

    theta = df[pcols].to_numpy(float)
    x = df[[ts_all[j] for j in keep_pos]].to_numpy(float)
    ok = np.isfinite(theta).all(1) & np.isfinite(x).all(1)
    theta, x = theta[ok], x[ok]

    LP = np.log(np.clip(theta, 1e-300, None))
    scale = np.median(np.abs(x), axis=0) + 1e-12
    Y = np.arcsinh(x / scale)
    N, P, K = len(LP), LP.shape[1], len(onames)

    # Same seed-0 permutation and test size as the GBM path, so resid_sd and r2
    # are directly comparable. Validation comes out of the training rows only.
    perm = np.random.default_rng(seed).permutation(N)
    n_test = max(500, int(N * TEST_FRAC))
    te, tr = perm[:n_test], perm[n_test:]
    n_val = max(500, int(len(tr) * VAL_FRAC))
    va, trf = tr[:n_val], tr[n_val:]

    mx, sx = LP[trf].mean(0), LP[trf].std(0) + 1e-12
    my, sy = Y[trf].mean(0), Y[trf].std(0) + 1e-12
    to = lambda A: torch.tensor(A, dtype=torch.float32, device=device)  # noqa: E731
    Xtr, Ytr = to((LP[trf] - mx) / sx), to((Y[trf] - my) / sy)
    Xva, Yva = to((LP[va] - mx) / sx), to((Y[va] - my) / sy)

    net = _make_net(P, K).to(device)
    opt = torch.optim.AdamW(net.parameters(), lr=LR, weight_decay=WEIGHT_DECAY)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=EPOCHS)
    lossf = nn.MSELoss()
    best, best_state, bad, epochs_run = np.inf, None, 0, 0
    for ep in range(EPOCHS):
        epochs_run = ep + 1
        net.train()
        idx = torch.randperm(len(Xtr), device=device)
        for i in range(0, len(idx), BATCH):
            b = idx[i:i + BATCH]
            opt.zero_grad()
            lossf(net(Xtr[b]), Ytr[b]).backward()
            opt.step()
        sched.step()
        net.eval()
        with torch.no_grad():
            v = float(lossf(net(Xva), Yva))
        if v < best - 1e-5:
            best, bad = v, 0
            best_state = {k: p.detach().cpu().clone() for k, p in net.state_dict().items()}
        else:
            bad += 1
            if bad >= PATIENCE:
                break
    net.load_state_dict({k: v.to(device) for k, v in best_state.items()})
    net.eval()

    with torch.no_grad():
        pred = net(to((LP[te] - mx) / sx)).cpu().numpy() * sy + my
    resid = np.array([float(np.std(Y[te, j] - pred[:, j])) for j in range(K)])
    r2 = np.array([float(r2_score(Y[te, j], pred[:, j])) for j in range(K)])

    emu = NNScenarioEmulator(
        scenario=scenario, param_names=pnames, obs_names=onames, asinh_scale=scale,
        state_dict={k: v.numpy() for k, v in best_state.items()},
        x_mean=mx, x_std=sx, y_mean=my, y_std=sy,
        resid_sd=resid, within_cohort=np.ones(K), r2=r2,
        sample_size=sample_size, center_only=center_only,
        omega_supported_frac=1.0, sd_pool=Y.std(axis=0),
    )
    if omega is None:
        from workflows.omega_prior import build_omega_center
        omega, _ = build_omega_center(list(pnames))
    within, supported, _ = within_cohort_from_omega(
        lambda LPz: emu.predict_asinh(LPz), LP[tr], np.asarray(omega, float), seed=seed
    )
    emu.within_cohort, emu.omega_supported_frac = within, supported

    if verbose:
        print(f"  {K} obs  {N} usable rows  {epochs_run} epochs ({device})  "
              f"median R²={np.median(r2):.3f}  "
              f"median resid/within={np.median(emu.resid_over_within):.3f}  "
              f"ω-supported={supported:.3f}")
    return emu


def build_nn_emulators(
    scenario_to_caldirs: dict,
    model_version: str,
    out_path: str | Path,
    *,
    cross_dirs=None,
    default_n: int = 100,
    anchor_scenario: str = "baseline_no_treatment",
    anchor_theta_hash: str | None = None,
    seed: int = 0,
    verbose: bool = True,
) -> tuple[dict, pd.DataFrame, dict]:
    """Build per-scenario NN emulators and save them.

    Writes ``out_path`` (torch: {"emulators", "meta"}) and, alongside it,
    ``nn_emulator_error_budget.csv``. Returns (emulators, budget_df, meta).
    """
    import torch

    out_path = Path(out_path)
    pools, anchor_hash = resolve_current_pools(
        list(scenario_to_caldirs), model_version, anchor_scenario, anchor_theta_hash
    )
    if verbose:
        print(f"Anchor θ-hash: {anchor_hash}  (model_version={model_version})")

    emulators, rows = {}, []
    for scen, cal_dirs in scenario_to_caldirs.items():
        if verbose:
            print(f"\nTraining NN emulator: {scen}")
        emu = build_nn_scenario_emulator(
            scen, pools[scen], cal_dirs, cross_dirs,
            default_n=default_n, seed=seed, verbose=verbose,
        )
        emulators[scen] = emu
        infl = emu.iqr_inflation
        for j, on in enumerate(emu.obs_names):
            n = int(emu.sample_size[j])
            se_med = 1.2533 * float(emu.within_cohort[j]) / np.sqrt(n)
            rows.append(dict(
                scenario=scen, observable=on, n=n,
                center_only=bool(emu.center_only[j]),
                r2=round(float(emu.r2[j]), 4),
                resid_sd=float(emu.resid_sd[j]),
                within_cohort=float(emu.within_cohort[j]),
                sd_pool=float(emu.sd_pool[j]),
                resid_over_within=round(float(emu.resid_over_within[j]), 4),
                iqr_inflation_pct=round(float(100.0 * infl[j]), 2),
                omega_supported_frac=round(float(emu.omega_supported_frac), 4),
                # the ratio that says whether a target is surrogate- or data-limited:
                # ε against the sampling SE of the log median at that target's real n
                se_med=se_med,
                eps_over_se=float(emu.resid_sd[j]) / se_med,
                n_eff=float((1.2533 * float(emu.within_cohort[j])
                             / np.hypot(se_med, float(emu.resid_sd[j]))) ** 2),
            ))

    meta = dict(
        model_version=model_version, anchor_scenario=anchor_scenario,
        anchor_theta_hash=anchor_hash, pools={k: str(v) for k, v in pools.items()},
        hidden=list(HIDDEN), dropout=DROPOUT, epochs=EPOCHS, batch=BATCH,
        patience=PATIENCE, lr=LR, weight_decay=WEIGHT_DECAY,
        default_n=int(default_n), seed=int(seed),
        created=_dt.datetime.now().isoformat(timespec="seconds"),
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)
    torch.save({"emulators": emulators, "meta": meta}, out_path)

    budget = pd.DataFrame(rows)
    budget_csv = out_path.with_name("nn_emulator_error_budget.csv")
    budget.to_csv(budget_csv, index=False)
    if verbose:
        print(f"\nSaved NN emulators → {out_path}")
        print(f"Saved error budget → {budget_csv}")
        lim = budget[budget.eps_over_se > 1]
        print(f"\nmedian R²={budget.r2.median():.3f}  "
              f"median resid/within={budget.resid_over_within.median():.3f}")
        print(f"surrogate-limited targets (ε > sampling SE): {len(lim)}/{len(budget)}")
        print(f"nominal patients {int(budget.n.sum())} → effective {budget.n_eff.sum():.0f}")
    return emulators, budget, meta


def load_nn_emulators(path: str | Path) -> dict:
    """Load an NN emulator bundle: {"emulators": {...}, "meta": {...}}."""
    import torch
    return torch.load(path, map_location="cpu", weights_only=False)
