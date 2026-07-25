"""θ→observable surrogate emulators for per-target-n hierarchical SBI.

The per-target-n hierarchical path needs cohort observables at each target's
REAL published sample size (n = 6…962), not a single global cohort size. That is
only affordable with a surrogate: instead of running the C++ simulator for a
large pool of patients per cohort, we draw the pool, emulate every observable
from θ, and compute each target's median+IQR from a subsample of size equal to
that target's real ``sample_size``.

The emulator is a per-scenario, per-observable gradient-boosted regressor fit on
the existing simulation pool: ``log θ → asinh(obs / scale)``. asinh + a robust
per-observable scale tame the heavy tails; GBM handles the nonlinearity. Because
the simulator is *deterministic*, the only error is approximation error — measured
here as a per-observable held-out residual SD relative to the within-cohort
(ω-driven) spread. That ratio is the surrogate's "MC error": IQR inflates by
``√(1+(resid/within)²)``. It is carried into the runner and reported next to the
posterior so consumers know which ω's are surrogate-limited.

The within-cohort denominator comes from the **layered omega prior**
(``targets/omega.py`` via ``workflows/omega_prior.py``), measured by pushing
ω-dispersed cohorts through the fitted emulator. It used to be ``‖J_i‖·ω₀`` with a
flat ω₀ = 0.4, which was wrong in both factors and made every ratio here
unquotable: see :func:`within_cohort_from_omega`. Read ``omega_supported_frac``
alongside the budget — with most parameters pinned in the pool, it bounds how much
of the population geometry these numbers describe at all.

For a neural-network emulator over the same pools and the same budget definitions,
see ``workflows/nn_emulator.py``; on the current pools it reaches held-out
R² ≈ 0.98 against the GBM's ≈ 0.87, because trees are a poor fit for a smooth
271-input deterministic map.

Pools are bound to the CURRENT model version by θ-matching every scenario pool
to an anchor (the largest current-version baseline pool): pools from the same
fused run share their θ matrix exactly, so a θ-hash match picks the coherent
5-pool set regardless of per-scenario config-hash differences.

Entry points:
    resolve_current_pools(...)   -> {scenario: parquet_path}, anchor_theta_hash
    build_emulators(...)         -> writes emulators.joblib + budget CSV
    load_emulators(path)         -> {"emulators": {...}, "meta": {...}}

See notes/calibration/reparameterized_hierarchical_spec.md and
scripts/compute_emulator.py (thin CLI).
"""

from __future__ import annotations

import datetime as _dt
import glob
import warnings
import hashlib
import os
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

CACHE_ROOT = Path("cache/sbi_simulations")
_THETA_HASH_ROWS = 2000          # rows of the param block folded into the θ-hash

# ω-dispersed cohorts used to measure the within-cohort reference spread. Cheap:
# these are emulator calls, not simulations.
_WITHIN_CENTRES = 40
_WITHIN_PER_COHORT = 2000


def within_cohort_from_omega(
    predict_asinh,
    LP_pool: np.ndarray,
    omega: np.ndarray,
    *,
    n_centres: int = _WITHIN_CENTRES,
    n_per_cohort: int = _WITHIN_PER_COHORT,
    seed: int = 0,
) -> tuple[np.ndarray, float, np.ndarray]:
    """Within-cohort observable spread induced by the layered omega prior.

    This replaces ``‖J_i‖·ω₀``, which was wrong twice over on the current pools.

    **Why the linearisation failed.** ``J`` came from an unregularised lstsq of Y
    on centred log-θ. 227 of 271 parameters have a pool log-sd of 0.001 — they are
    pinned — so the design's smallest singular value is ~0.16 against a largest of
    324 and the fit puts enormous coefficients on directions that carry no signal.
    The resulting ``within_cohort`` came out ~12x LARGER than the observable's total
    spread across the whole prior-spanning pool, which is impossible for a
    within-cohort quantity.

    **Why the flat ω₀ failed.** ω₀ = 0.4 on every parameter is ~400x the median
    pool log-sd, so an ω₀-dispersed cohort is far wider than the prior and lands the
    emulator outside the region it was trained on. Measuring there returns
    extrapolation noise, not spread. More importantly it is the error
    ``targets/omega.py`` exists to prevent: population geometry read off a
    convenient constant instead of the layered omega prior.

    So: disperse by the real per-parameter ω, push through the emulator, take the
    SD. Two honesty requirements come with it.

    Dispersion is clipped per parameter to the pool's own log-sd. Where ω exceeds
    what the pool varied, the emulator has never seen that variation and cannot
    report its effect; clipping keeps the measurement in-support instead of
    returning a confident extrapolation.

    The clipped fraction is returned, not swallowed. ``omega_supported_frac`` is
    ``Σ ω_eff² / Σ ω²``: the share of the population's nominal log-variance the pool
    can actually express. Well below 1 means the surrogate is blind to most of the
    population geometry, and no error budget computed from it is meaningful.

    Args:
        predict_asinh: ``log θ (rows) -> Y`` in **asinh** space, the space the
            residual budget is measured in.
        LP_pool: the pool's log-θ matrix; supplies both the centres and the
            per-parameter support.
        omega: per-parameter population log-sd from the omega layer, aligned to
            ``LP_pool``'s columns.

    Returns:
        ``(within, omega_supported_frac, omega_eff)``.
    """
    omega = np.asarray(omega, dtype=np.float64)
    if omega.shape[0] != LP_pool.shape[1]:
        raise ValueError(
            f"omega has {omega.shape[0]} entries, pool has {LP_pool.shape[1]} params"
        )
    pool_sd = LP_pool.std(axis=0)
    omega_eff = np.minimum(omega, pool_sd)
    denom = float(np.sum(omega ** 2))
    supported = float(np.sum(omega_eff ** 2) / denom) if denom > 0 else 0.0

    rng = np.random.default_rng(seed)
    centres = LP_pool[rng.choice(len(LP_pool), size=min(n_centres, len(LP_pool)),
                                 replace=False)]
    sds = []
    for c in centres:
        z = rng.normal(0.0, 1.0, size=(n_per_cohort, LP_pool.shape[1])) * omega_eff
        sds.append(predict_asinh(c + z).std(axis=0))
    # median over centres: the reference spread should not be set by one outlier θ
    return np.median(np.vstack(sds), axis=0) + 1e-12, supported, omega_eff


# ---------------------------------------------------------------------------
# Pool resolution — θ-match every scenario pool to a current anchor.
# ---------------------------------------------------------------------------

def _pool_parquets(scenario: str, model_version: str) -> list[str]:
    """Base training test-stats parquets for a scenario under the version prefix.

    A base pool dir ends EXACTLY in ``_{scenario}`` (suffix pools —
    ``_posterior_predictive_<hash>`` etc. — end in their suffix, so they do not
    match). Returns one parquet per matching base pool.
    """
    out: list[str] = []
    for d in glob.glob(str(CACHE_ROOT / f"{model_version}_*_{scenario}")):
        if not os.path.isdir(d):
            continue
        pqs = glob.glob(os.path.join(d, "test_stats", "*", "test_stats.parquet"))
        if not pqs:
            continue
        if len(pqs) > 1:
            # Each test_stats/<hash>/ is a distinct observable configuration. Taking
            # pqs[0] would pick by filesystem order, which is not deterministic and
            # could silently hand back a pool built from a different target set.
            pqs = sorted(pqs, key=_mtime, reverse=True)
            warnings.warn(
                f"{len(pqs)} test-stats configurations under {os.path.basename(d)}; "
                f"using the newest ({os.path.basename(os.path.dirname(pqs[0]))}). "
                f"These correspond to different calibration-target sets.",
                RuntimeWarning,
                stacklevel=2,
            )
        out.append(pqs[0])
    return out


def _num_rows(parquet_path: str) -> int:
    import pyarrow.parquet as pq
    return pq.ParquetFile(parquet_path).metadata.num_rows


def _theta_hash(parquet_path: str, n_rows: int = _THETA_HASH_ROWS) -> str:
    """md5 of the first ``n_rows`` of the sorted param block.

    Pools from the same fused run share their θ matrix exactly, so this hash
    identifies the coherent cross-scenario set independent of config-hash.
    """
    import pyarrow.parquet as pq
    pf = pq.ParquetFile(parquet_path)
    cols = sorted(c for c in pf.schema.names if c.startswith("param:"))
    tb = pf.read(columns=cols)
    arr = np.column_stack([tb.column(c).to_numpy()[:n_rows] for c in cols])
    return hashlib.md5(np.ascontiguousarray(arr).tobytes()).hexdigest()[:12]


def _mtime(parquet_path: str) -> float:
    return os.path.getmtime(parquet_path)


def newest_pool_hash(
    anchor_scenario: str = "baseline_no_treatment",
    model_version: str = None,
) -> str:
    """θ-hash of the FRESHEST (newest-by-mtime) base pool for ``anchor_scenario``.

    The explicit, opt-in "give me the pool I just simulated" selector. Note this
    is newest-by-**mtime**, NOT newest-of-largest — a fresh 10k re-sim wins over a
    stale 70k pool, which is the whole point. ``resolve_current_pools`` itself no
    longer guesses; callers that want the freshest pool call this and pass the
    result in, so the choice is visible at the call site.
    """
    if model_version is None:
        raise ValueError("newest_pool_hash requires an explicit model_version.")
    pools = _pool_parquets(anchor_scenario, model_version)
    if not pools:
        raise FileNotFoundError(
            f"No {anchor_scenario} training pool for model_version="
            f"{model_version!r} under {CACHE_ROOT}."
        )
    return _theta_hash(max(pools, key=_mtime))


def resolve_current_pools(
    scenario_names,
    model_version: str,
    anchor_scenario: str = "baseline_no_treatment",
    anchor_theta_hash: str = None,
) -> tuple[dict[str, str], str]:
    """Map each scenario to its current-config training pool via θ-matching.

    ``anchor_theta_hash`` is REQUIRED — there is no default pool selection. The
    old "newest-of-largest" fallback silently let a stale, larger pool win over a
    fresh smaller re-sim, so it was removed: every caller must name the pool it
    means. Use ``newest_pool_hash(anchor_scenario, model_version)`` at the call
    site if you explicitly want the freshest one.

    The anchor is the largest pool matching ``anchor_theta_hash`` for
    ``anchor_scenario``; every other scenario's pool must share that θ-hash (same
    fused run → identical θ block). Raises if a scenario has no θ-matched pool.
    Returns ``({scenario: parquet}, anchor_theta_hash)``.
    """
    if anchor_theta_hash is None:
        raise ValueError(
            "resolve_current_pools requires an explicit anchor_theta_hash — the "
            "newest-of-largest default was removed because a stale larger pool "
            "silently won over a fresh re-sim. Pass a θ-hash, or call "
            "newest_pool_hash(anchor_scenario, model_version) to select the "
            "freshest pool explicitly."
        )
    scenario_names = list(scenario_names)
    anchor_pools = _pool_parquets(anchor_scenario, model_version)
    if not anchor_pools:
        raise FileNotFoundError(
            f"No {anchor_scenario} training pool for model_version="
            f"{model_version!r} under {CACHE_ROOT}. Run the base SBI sim first."
        )
    matched = [p for p in anchor_pools if _theta_hash(p) == anchor_theta_hash]
    if not matched:
        raise FileNotFoundError(
            f"No {anchor_scenario} pool with θ-hash {anchor_theta_hash}."
        )
    anchor = max(matched, key=_num_rows)
    anchor_hash = anchor_theta_hash

    resolved: dict[str, str] = {}
    for scen in scenario_names:
        if scen == anchor_scenario:
            resolved[scen] = anchor
            continue
        cands = _pool_parquets(scen, model_version)
        matched = [p for p in cands if _theta_hash(p) == anchor_hash]
        if not matched:
            raise FileNotFoundError(
                f"No θ-matched pool for scenario {scen!r} (anchor θ-hash "
                f"{anchor_hash} from {anchor_scenario}). Found {len(cands)} "
                f"{scen} pools but none share the anchor θ — the current "
                f"5-scenario set was not simulated together. Re-run the base SBI "
                f"sim so all scenarios share one θ draw."
            )
        resolved[scen] = max(matched, key=_num_rows)
    return resolved, anchor_hash


def scenario_observable_map(scenario, cal_dirs, cross_dirs, default_n: int = 100):
    """Authoritative ts:j → (id, sample_size, is_cross) map for a scenario.

    Reproduces the fused simulator's derive order exactly:
    ``load_calibration_targets(cal_dirs) ++ build_cross_input_test_stats_df``.
    The concatenated row j is the pool's ``ts:j`` (verified: cal+cross count ==
    pool ts-column count for every scenario). Cross-input rows carry a ``::role``
    suffix and are flagged ``is_cross`` — the runner strips these from the NPE
    observables, so per-target-n uses the standalone rows only.

    Returns a DataFrame indexed by ts position with columns
    ``[test_statistic_id, sample_size, is_cross, center_only]``.

    Per-target ``sample_size`` is the REAL published patient count (the calibration
    df ``sample_size`` column — NOT the bootstrap replicate count, which is a
    smooth 100k–1M-sample representation of the population). ``center_only`` marks
    targets whose observed summary is CI95-derived rather than from an across-
    patient samples array — the SAME condition the anchor producer uses to fall
    back to ci95 (``load_population_samples`` returns None). For those, per-target-n
    subsampling uses ``default_n`` (a degenerate tiny-n summary would otherwise
    mistrain the NPE).
    """
    from maple.core.calibration import load_calibration_targets, load_cross_scenario_targets
    from qsp_hpc.batch.cross_scenario_derive import build_cross_input_test_stats_df
    from qsp_inference.targets import load_population_samples

    cal = load_calibration_targets(list(cal_dirs)).reset_index(drop=True)
    ids = cal["test_statistic_id"].tolist()
    samples = load_population_samples(ids, list(cal_dirs), verbose=False)
    rows = []
    for i, tid in enumerate(ids):
        s = samples[i]
        has_samples = s is not None and int(np.isfinite(np.asarray(s)).sum()) >= 4
        df_n = cal.iloc[i].get("sample_size", np.nan)
        # center_only: observed IQR would use CI95 (no population samples), OR the
        # published n is too small for a meaningful IQR.
        center_only = (not has_samples) or not (pd.notna(df_n) and df_n >= 4)
        n = int(default_n) if center_only else int(df_n)
        rows.append(dict(test_statistic_id=tid, sample_size=n,
                         is_cross=False, center_only=center_only))

    for cd in (cross_dirs or []):
        try:
            cdf = load_cross_scenario_targets(cd)
        except Exception:
            continue
        cr = build_cross_input_test_stats_df(cdf, scenario)
        if cr is None or not len(cr):
            continue
        for _, r in cr.iterrows():
            rows.append(dict(test_statistic_id=r["test_statistic_id"],
                             sample_size=int(default_n), is_cross=True,
                             center_only=True))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# The emulator itself.
# ---------------------------------------------------------------------------

@dataclass
class ScenarioEmulator:
    """Per-scenario θ→observable surrogate + its approximation-error budget.

    ``predict`` returns observables in RAW (untransformed) space. All error
    arrays are aligned to ``obs_names``:
      - ``resid_sd``      per-observable held-out residual SD (asinh space)
      - ``within_cohort`` the ω-driven within-cohort spread (asinh), measured by
        pushing omega-layer-dispersed cohorts through the emulator
        (:func:`within_cohort_from_omega`)
      - ``r2``            held-out R² (asinh space)
      - ``sample_size``   the target's real published n (per-target-n subsample)

    ``omega_supported_frac`` is the share of the population's nominal log-variance
    the pool actually varied. Read it before quoting any ratio built on
    ``within_cohort``: at a low value the surrogate is blind to most of the
    population geometry and the budget describes only the part it can see.
    """

    scenario: str
    param_names: list          # emulator's own param order (from the pool)
    obs_names: list
    asinh_scale: np.ndarray    # (n_obs,) robust per-observable scale
    models: list               # per-observable LightGBM regressors (fast native predict)
    resid_sd: np.ndarray       # (n_obs,)
    within_cohort: np.ndarray  # (n_obs,)
    r2: np.ndarray             # (n_obs,)
    sample_size: np.ndarray    # (n_obs,) per-target-n subsample size
    center_only: np.ndarray    # (n_obs,) bool: observed IQR is CI95-derived
    omega_supported_frac: float = 1.0   # Σω_eff²/Σω² over the pool's support
    sd_pool: np.ndarray = None          # (n_obs,) total asinh spread across the pool

    # ---- error budget (derived) ----
    @property
    def resid_over_within(self) -> np.ndarray:
        return self.resid_sd / self.within_cohort

    @property
    def iqr_inflation(self) -> np.ndarray:
        """Fractional IQR inflation the surrogate injects, √(1+(r/w)²)−1."""
        return np.sqrt(1.0 + self.resid_over_within ** 2) - 1.0

    # ---- prediction ----
    def _reindex(self, log_theta: np.ndarray, param_names) -> np.ndarray:
        """Reorder incoming log-θ columns to the emulator's param order."""
        if list(param_names) == list(self.param_names):
            return np.asarray(log_theta, dtype=np.float64)
        pos = {n: i for i, n in enumerate(param_names)}
        missing = [n for n in self.param_names if n not in pos]
        if missing:
            raise KeyError(
                f"emulator[{self.scenario}] needs params not supplied: "
                f"{missing[:5]}{'…' if len(missing) > 5 else ''}"
            )
        idx = [pos[n] for n in self.param_names]
        return np.asarray(log_theta, dtype=np.float64)[:, idx]

    def predict(self, log_theta: np.ndarray, param_names) -> np.ndarray:
        """log θ (rows) → observables in RAW space, (n_rows, n_obs).

        Per-observable LightGBM predict — native C++ (10–50× faster than sklearn's
        ``HistGradientBoostingRegressor.predict``, which was ~400 µs/patient and made
        the runner's millions-of-patients inner loop take hours). ``param_names``
        labels ``log_theta``'s columns. No noise injected: the surrogate is
        deterministic and its approximation error is reported (not added) via the
        budget.
        """
        X = self._reindex(log_theta, param_names)
        preds = np.column_stack([m.predict(X) for m in self.models])   # asinh space
        return self.asinh_scale[None, :] * np.sinh(preds)              # raw space


def _default_model_kwargs() -> dict:
    # LightGBM: same histogram-GBM accuracy as sklearn's HistGBM (~0.9 R²) but a
    # native predict fast enough for the runner's inner loop.
    return dict(
        n_estimators=400,
        num_leaves=31,
        learning_rate=0.05,
        min_child_samples=20,
        subsample=0.8,
        subsample_freq=1,
        colsample_bytree=0.8,
        reg_lambda=1.0,
        n_jobs=-1,
        verbose=-1,
    )


def build_scenario_emulator(
    scenario: str,
    pool_path: str,
    cal_dirs,
    cross_dirs,
    *,
    default_n: int = 100,
    model_kwargs: dict | None = None,
    test_frac: float = 0.1,
    omega: np.ndarray | None = None,
    seed: int = 0,
) -> ScenarioEmulator:
    """Fit a per-observable emulator on ``pool_path`` and measure its budget.

    Observables are named/sized from :func:`scenario_observable_map` (the fused
    simulator's derive order), NOT the pool's positional ``ts:j`` labels. Cross-
    input columns (``::role``) are excluded — they are not NPE observables.
    """
    import lightgbm as lgb
    from sklearn.metrics import r2_score

    model_kwargs = model_kwargs or _default_model_kwargs()
    df = pd.read_parquet(pool_path)
    pcols = [c for c in df.columns if c.startswith("param:")]
    pnames = [c[len("param:"):] for c in pcols]

    omap = scenario_observable_map(scenario, cal_dirs, cross_dirs, default_n=default_n)
    # Columns are keyed by test_statistic_id, so take them BY NAME in derive
    # order rather than by position. A pool built from a different target set now
    # names the mismatch instead of silently pairing the wrong column.
    ts_all = [f"ts:{tid}" for tid in omap["test_statistic_id"]]
    missing = [c for c in ts_all if c not in df.columns]
    if missing:
        raise ValueError(
            f"{scenario}: pool is missing {len(missing)} of the {len(ts_all)} "
            f"observables this scenario derives (e.g. {missing[:5]}). The pool "
            f"was simulated from a different calibration-target set — re-simulate."
        )
    # Keep standalone observables (drop cross ``::role`` inputs), in ts order.
    keep_pos = [j for j in range(len(ts_all)) if not bool(omap.iloc[j]["is_cross"])]
    onames = [omap.iloc[j]["test_statistic_id"] for j in keep_pos]
    sample_size = np.array([int(omap.iloc[j]["sample_size"]) for j in keep_pos], dtype=int)
    center_only = np.array([bool(omap.iloc[j]["center_only"]) for j in keep_pos], dtype=bool)
    keep_cols = [ts_all[j] for j in keep_pos]

    theta = df[pcols].to_numpy(float)
    x = df[keep_cols].to_numpy(float)
    ok = np.isfinite(theta).all(1) & np.isfinite(x).all(1)
    theta, x = theta[ok], x[ok]
    n_obs = len(onames)

    LP = np.log(np.clip(theta, 1e-300, None))
    scale = np.median(np.abs(x), axis=0) + 1e-12
    Y = np.arcsinh(x / scale)

    N = len(LP)
    rng = np.random.default_rng(seed)
    perm = rng.permutation(N)
    n_test = max(500, int(N * test_frac))
    te, tr = perm[:n_test], perm[n_test:]

    # Per-observable LightGBM (trees are scale-invariant — no input standardization).
    models, resid, r2 = [], np.zeros(n_obs), np.zeros(n_obs)
    for j in range(n_obs):
        reg = lgb.LGBMRegressor(random_state=seed, **model_kwargs)
        reg.fit(LP[tr], Y[tr, j])
        pred = reg.predict(LP[te])
        resid[j] = float(np.std(Y[te, j] - pred))
        r2[j] = float(r2_score(Y[te, j], pred))
        models.append(reg)

    # within-cohort (ω-driven) reference spread, measured through the fitted
    # emulator rather than through a linearisation (see within_cohort_from_omega
    # for why the ‖J‖·ω₀ form was wrong). Needs the models, so it runs after the fit.
    if omega is None:
        from workflows.omega_prior import build_omega_center
        omega, _ = build_omega_center(list(pnames))
    within, supported, _ = within_cohort_from_omega(
        lambda LPz: np.column_stack([m.predict(LPz) for m in models]),
        LP[tr], np.asarray(omega, dtype=float), seed=seed,
    )

    return ScenarioEmulator(
        scenario=scenario,
        param_names=pnames,
        obs_names=onames,
        asinh_scale=scale,
        models=models,
        resid_sd=resid,
        within_cohort=within,
        r2=r2,
        sample_size=sample_size,
        center_only=center_only,
        omega_supported_frac=supported,
        sd_pool=Y.std(axis=0),
    )


def build_emulators(
    scenario_to_caldirs: dict,
    model_version: str,
    out_path: str | Path,
    *,
    cross_dirs=None,
    default_n: int = 100,
    model_kwargs: dict | None = None,
    anchor_scenario: str = "baseline_no_treatment",
    anchor_theta_hash: str | None = None,
    seed: int = 0,
    verbose: bool = True,
) -> tuple[dict, pd.DataFrame, dict]:
    """Build per-scenario emulators for the current model version and save them.

    Writes ``out_path`` (joblib: {"emulators", "meta"}) and, alongside it,
    ``emulator_error_budget.csv`` — the per-observable MC-error report
    (resid/within, IQR-inflation %). Returns (emulators, budget_df, meta).
    """
    out_path = Path(out_path)
    model_kwargs = model_kwargs or _default_model_kwargs()
    pools, anchor_hash = resolve_current_pools(
        list(scenario_to_caldirs), model_version, anchor_scenario, anchor_theta_hash
    )
    if verbose:
        print(f"Anchor θ-hash: {anchor_hash}  (model_version={model_version})")
        for scen, p in pools.items():
            print(f"  {scen:45s} {_num_rows(p)} rows  {Path(p).parent.parent.parent.name}")

    emulators, budget_rows = {}, []
    for scen, cal_dirs in scenario_to_caldirs.items():
        if verbose:
            print(f"\nTraining emulator: {scen}")
        emu = build_scenario_emulator(
            scen, pools[scen], cal_dirs, cross_dirs,
            default_n=default_n, model_kwargs=model_kwargs, seed=seed,
        )
        emulators[scen] = emu
        r_w = emu.resid_over_within
        infl = emu.iqr_inflation
        for j, on in enumerate(emu.obs_names):
            budget_rows.append(dict(
                scenario=scen, observable=on, n=int(emu.sample_size[j]),
                center_only=bool(emu.center_only[j]),
                r2=round(float(emu.r2[j]), 4),
                resid_sd=float(emu.resid_sd[j]),
                within_cohort=float(emu.within_cohort[j]),
                resid_over_within=round(float(r_w[j]), 4),
                iqr_inflation_pct=round(float(100.0 * infl[j]), 2),
                sd_pool=float(emu.sd_pool[j]),
                omega_supported_frac=round(float(emu.omega_supported_frac), 4),
            ))
        if verbose:
            med_r2 = float(np.median(emu.r2))
            med_rw = float(np.median(r_w))
            print(f"  {len(emu.obs_names)} obs  median R²={med_r2:.3f}  "
                  f"median resid/within={med_rw:.3f}  "
                  f"median IQR-inflation={100*float(np.median(infl)):.1f}%  "
                  f"ω-supported={emu.omega_supported_frac:.3f}")

    import joblib
    meta = dict(
        model_version=model_version,
        anchor_scenario=anchor_scenario,
        anchor_theta_hash=anchor_hash,
        pools={k: str(v) for k, v in pools.items()},
        model_kwargs=model_kwargs,
        default_n=int(default_n),
        seed=int(seed),
        created=_dt.datetime.now().isoformat(timespec="seconds"),
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)
    joblib.dump({"emulators": emulators, "meta": meta}, out_path)

    budget = pd.DataFrame(budget_rows)
    budget_csv = out_path.with_name("emulator_error_budget.csv")
    budget.to_csv(budget_csv, index=False)
    if verbose:
        print(f"\nSaved emulators → {out_path}")
        print(f"Saved error budget → {budget_csv}")
        worst = budget.sort_values("resid_over_within", ascending=False).head(8)
        print("\nWorst-8 observables by surrogate error (resid/within):")
        for _, r in worst.iterrows():
            print(f"  {r['scenario'][:24]:24s} {r['observable'][:26]:26s} "
                  f"n={r['n']:>4d} R²={r['r2']:.3f} r/w={r['resid_over_within']:.3f} "
                  f"IQR+{r['iqr_inflation_pct']:.1f}%")
    return emulators, budget, meta


def load_emulators(path: str | Path) -> dict:
    """Load an emulators.joblib bundle: {"emulators": {...}, "meta": {...}}."""
    import joblib
    return joblib.load(path)


def emulator_budget_df(emulators: dict) -> pd.DataFrame:
    """Per-observable surrogate-error budget from a loaded emulators dict.

    The "MC error" of the surrogate: for each observable, ``resid_over_within``
    is the per-patient approximation error relative to the ω-driven within-cohort
    spread, and ``iqr_inflation_pct`` is how much that inflates the emulated
    cohort IQR (√(1+(r/w)²)−1). Consumers read this next to the posterior to know
    which ω directions are surrogate-limited. Sorted worst-first.
    """
    rows = []
    for scen, emu in emulators.items():
        r_w = emu.resid_over_within
        infl = emu.iqr_inflation
        for j, on in enumerate(emu.obs_names):
            rows.append(dict(
                scenario=scen, observable=on, n=int(emu.sample_size[j]),
                center_only=bool(emu.center_only[j]),
                r2=round(float(emu.r2[j]), 4),
                resid_over_within=round(float(r_w[j]), 4),
                iqr_inflation_pct=round(float(100.0 * infl[j]), 2),
            ))
    return pd.DataFrame(rows).sort_values("resid_over_within", ascending=False).reset_index(drop=True)
