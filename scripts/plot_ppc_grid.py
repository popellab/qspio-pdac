"""Posterior-predictive histogram grid across all calibration targets in a run.

For each calibration target in an SBI run dir, reads N posterior-predictive
draws from the cached test_stats.parquet and plots the predictive density
(filled) with the **observed distribution** overlaid (darkorange step density)
plus the observed median line. The observed distribution is the actual
**bootstrap sample set produced by the target's own maple distribution_code**
— captured by intercepting the np.median/percentile reductions the code runs on
its samples (see maple_bootstrap_samples). Analytic codes that never sample show
no orange curve (median line only). Showing both densities makes the actual
distributional overlap visible per panel — not just whether the obs point lands
in the interval. Fill color still flags the point-coverage verdict:

  green  — observed median falls inside PPC q05-q95 (PPC covers obs)
  red    — observed median outside PPC q05-q95
  gray   — no observed CI95 in YAML (truly mechanism-only / orphan)

Discovers PPC parquets by globbing the run dir's manifest or cache root.
Vector output (PDF + SVG); PNG optional.

Usage:
    # From a worktree, default run dir is figures/sbi_multi/, latest PPC pool:
    python scripts/plot_ppc_grid.py

    # Pick a specific run dir:
    python scripts/plot_ppc_grid.py --run-dir figures/sbi_multi_hvasc_v2

    # Pick a specific output stem (writes <stem>.pdf and <stem>.svg):
    python scripts/plot_ppc_grid.py --output figures/sbi_multi/ppc_grid_post_m2_fix

    # Also write a PNG (useful for quick eyeballing in notebooks):
    python scripts/plot_ppc_grid.py --png
"""
from __future__ import annotations

import argparse
import sys
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path.cwd()  # defaults to the worktree the script is invoked from;
                   # overridable via --repo-root when running cross-worktree.

SCENARIO_TO_CALDIRS = {
    "baseline_no_treatment": ["baseline_no_treatment", "mechanistic/baseline_no_treatment"],
    "gvax_neoadjuvant_zheng2022": ["gvax_neoadjuvant", "mechanistic/gvax_neoadjuvant"],
    "gvax_nivo_neoadjuvant_zheng2022": ["gvax_nivo_neoadjuvant", "mechanistic/gvax_nivo_neoadjuvant"],
    "gvax_neoadjuvant_longterm": ["gvax_neoadjuvant", "mechanistic/gvax_neoadjuvant_longterm"],
    "gvax_nivo_neoadjuvant_longterm": ["gvax_nivo_neoadjuvant", "mechanistic/gvax_nivo_neoadjuvant_longterm"],
    "clinical_progression": ["clinical_progression", "mechanistic/clinical_progression"],
}


def _cal_targets_root(repo_root: Path) -> Path:
    return repo_root / "calibration_targets"


def _search_dir(scen_dir: Path, obs_name: str) -> Path | None:
    if not scen_dir.exists():
        return None
    for c in [scen_dir / f"{obs_name}_PDAC_deriv001.yaml",
              scen_dir / f"{obs_name}_PDAC_deriv002.yaml",
              scen_dir / f"{obs_name}.yaml"]:
        if c.exists():
            return c
    for f in scen_dir.glob(f"{obs_name}*.yaml"):
        if "excluded" not in f.parts:
            return f
    # Field-based fallback: the citation-suffix observables (e.g.,
    # cd8_exhausted_fraction_shen2017) live in YAMLs whose filename strips
    # the suffix but whose calibration_target_id field carries it.
    for f in scen_dir.glob("*.yaml"):
        if "excluded" in f.parts:
            continue
        try:
            d = yaml.safe_load(f.read_text())
        except Exception:
            continue
        if not isinstance(d, dict):
            continue
        if d.get("target_id") == obs_name or d.get("calibration_target_id") == obs_name:
            return f
        obs = d.get("observable", {}) or {}
        if obs.get("name") == obs_name:
            return f
    return None


def get_target_yaml(scenario: str, obs_name: str, repo_root: Path) -> Path | None:
    for caldir in SCENARIO_TO_CALDIRS.get(scenario, [scenario]):
        scen_dir = _cal_targets_root(repo_root) / caldir
        found = _search_dir(scen_dir, obs_name)
        if found is not None:
            return found
    return None


def load_target_ci(yaml_path: Path) -> tuple[float | None, tuple[float, float] | None]:
    d = yaml.safe_load(yaml_path.read_text())
    em = d.get("empirical_data", {}) or {}
    med = em.get("median")
    ci = em.get("ci95")
    if isinstance(med, list) and med:
        med = med[0]
    if isinstance(ci, list) and ci and isinstance(ci[0], list):
        ci = tuple(ci[0])
    elif isinstance(ci, (list, tuple)) and len(ci) == 2:
        ci = tuple(ci)
    else:
        ci = None
    return med, ci


def maple_bootstrap_samples(yaml_path: Path) -> np.ndarray | None:
    """Observed bootstrap samples for a calibration target — thin wrapper over
    maple's ``capture_bootstrap_samples`` (the single source of this mechanism).
    Returns None for analytic/closed-form codes or if maple is unavailable.
    """
    try:
        from maple.core.calibration import capture_bootstrap_samples
    except Exception:
        return None
    try:
        return capture_bootstrap_samples(str(yaml_path))
    except Exception:
        return None


def discover_ppc_parquets(cache_root: Path,
                          allowed_scenarios: set[str] | None = None,
                          max_mtime: float | None = None) -> dict[str, Path]:
    """Find the PPC test_stats.parquet per scenario under cache_root closest to
    (but not after) `max_mtime`. If `max_mtime` is None, picks the newest.

    `allowed_scenarios` restricts to scenarios actually present in the run.
    `max_mtime` should be the run's predictive_summary.csv timestamp so we
    don't grab PPC parquets generated AFTER this run (e.g., a later SBI run
    that reused the same scenario hash). Without this filter, plotting an
    older run dir would silently show today's posterior, not the historical.
    """
    pools = sorted(cache_root.glob("*_posterior_predictive_*"))
    by_scen: dict[str, Path] = {}
    for pool in pools:
        name = pool.name
        for scen in SCENARIO_TO_CALDIRS:
            if allowed_scenarios is not None and scen not in allowed_scenarios:
                continue
            if f"_{scen}_posterior_predictive_" in name:
                ts = pool / "test_stats.parquet"
                if not ts.exists():
                    break
                mtime = ts.stat().st_mtime
                if max_mtime is not None and mtime > max_mtime + 600:
                    # 10-min buffer for the lag between PPC sims finishing
                    # and predictive_summary.csv being written.
                    break
                # Prefer newest among those ≤ max_mtime
                if scen not in by_scen or mtime > by_scen[scen].stat().st_mtime:
                    by_scen[scen] = ts
                break
    return by_scen


def scenarios_in_run(run_dir: Path) -> set[str] | None:
    """Read predictive_summary.csv to get the scenarios actually present in this run.
    Returns None if the file doesn't exist (older runs); caller falls back to
    discovering all scenarios from cache."""
    summ = run_dir / "predictive_summary.csv"
    if not summ.exists():
        return None
    import pandas as pd
    df = pd.read_csv(summ)
    return set(df["observable"].apply(lambda x: x.split("/")[0]).unique())


def collect_data(ppc_files: dict[str, Path], repo_root: Path,
                 prior_files: dict[str, Path] | None = None) -> list[dict]:
    rows = []
    for scen, ppc_path in ppc_files.items():
        df = pd.read_parquet(ppc_path)
        obs_cols = [c for c in df.columns if c.startswith("ts:")]
        # Prior pool (optional): positional ts:0..N columns, remapped to the
        # posterior parquet's ts column order (same scenario test-stat ordering).
        prior_df = None
        if prior_files and scen in prior_files:
            try:
                prior_df = pd.read_parquet(prior_files[scen])
                prior_ts = [c for c in prior_df.columns if c.startswith("ts:")]
                if len(prior_ts) != len(obs_cols):
                    prior_df = None  # ordering ambiguous; skip prior for this scenario
            except Exception:
                prior_df = None
        for idx, col in enumerate(obs_cols):
            obs_name = col[3:]
            ypath = get_target_yaml(scen, obs_name, repo_root)
            med, ci = (None, None)
            obs_samples = None
            if ypath is not None:
                try:
                    med, ci = load_target_ci(ypath)
                except Exception:
                    pass
                obs_samples = maple_bootstrap_samples(ypath)
            vals = pd.to_numeric(df[col], errors="coerce").dropna()
            prior_vals = None
            if prior_df is not None:
                prior_vals = pd.to_numeric(prior_df[f"ts:{idx}"], errors="coerce").dropna().values
            rows.append({
                "scenario": scen,
                "target": obs_name,
                "values": vals.values,
                "prior_values": prior_vals,
                "obs_med": float(med) if med is not None else None,
                "ci95": ci,
                "obs_samples": obs_samples,
                "yaml_found": ypath is not None,
            })
    return rows


def overlap_coefficient(pred: np.ndarray, obs: np.ndarray, bins) -> float:
    """Overlapping coefficient (OVL) between the predictive and observed sample
    distributions: the shared probability mass under a common binning,
    ``sum_i min(p_pred_i, p_obs_i)``. Range [0, 1] — 1 = identical, 0 = disjoint.
    Bin-mass normalized so it is independent of (possibly log-spaced) bin widths.
    """
    ph, _ = np.histogram(pred, bins=bins)
    oh, _ = np.histogram(obs, bins=bins)
    ps, os_ = ph.sum(), oh.sum()
    if ps == 0 or os_ == 0:
        return float("nan")
    p = ph / ps
    o = oh / os_
    return float(np.minimum(p, o).sum())


def yrep_samples(pred: np.ndarray, med, ci, seed: int = 42) -> np.ndarray | None:
    """Parametric y_rep: convolve the predictive with a lognormal/Gaussian noise
    refit of the CI95 endpoints (family chosen by which space the CI is more
    symmetric in) — the legacy add_observation_noise model. Used only on the
    --parametric-noise path; the empirical path (yrep_empirical) is the default.

    Implemented locally so the diagnostic tool does not depend on the exact
    add_observation_noise signature. The CI95 already reflects the observed
    *statistic's* uncertainty, so no sqrt(n) SEM rescale is applied (matches how
    these calibration targets bootstrap the median). Returns None when median/CI
    are missing or degenerate (caller falls back to the raw predictive).
    """
    if med is None or ci is None:
        return None
    lo, hi = ci
    if not (np.isfinite(lo) and np.isfinite(hi) and hi > lo and lo > 0 and med > 0):
        return None
    x = np.asarray(pred, dtype=float)
    rng = np.random.default_rng(seed)
    log_upper, log_lower = np.log(hi / med), np.log(med / lo)
    add_upper, add_lower = hi - med, med - lo
    log_asym = abs(log_upper - log_lower) / max(log_upper + log_lower, 1e-10)
    add_asym = abs(add_upper - add_lower) / max(add_upper + add_lower, 1e-10)
    if log_asym <= add_asym:
        sigma = (np.log(hi) - np.log(lo)) / (2 * 1.96)
        out = x * np.exp(rng.normal(0, sigma, size=x.shape[0]))
    else:
        sigma = (hi - lo) / (2 * 1.96)
        out = x + rng.normal(0, sigma, size=x.shape[0])
    return out[np.isfinite(out)]


def make_bins(plot_arrays: list, obs: np.ndarray | None, clip_pct: float,
              nbins: int = 40):
    """Build histogram bins over a robust range. The predictive/prior arrays are
    clipped to [clip_pct, 100-clip_pct] percentiles so a few extreme-tail draws
    don't stretch the axis and collapse the bulk into one bin; the observed
    distribution is never clipped (it is the reference). Returns (bins, use_log,
    lo, hi). use_log is decided on full positivity and a >100x clipped span.
    """
    arrs = [np.asarray(a, float)[np.isfinite(np.asarray(a, float))]
            for a in plot_arrays if a is not None and len(a)]
    arrs = [a for a in arrs if a.size]
    cat = np.concatenate(arrs) if arrs else np.array([0.0, 1.0])
    if clip_pct and clip_pct > 0:
        lo = float(np.percentile(cat, clip_pct)); hi = float(np.percentile(cat, 100 - clip_pct))
    else:
        lo, hi = float(cat.min()), float(cat.max())
    if obs is not None:
        o = np.asarray(obs, float); o = o[np.isfinite(o)]
        if o.size:
            lo = min(lo, float(o.min())); hi = max(hi, float(o.max()))
    if not (hi > lo):
        lo, hi = float(cat.min()), float(cat.max())
        if not (hi > lo):
            hi = lo + 1.0
    use_log = bool((cat > 0).all() and lo > 0 and (hi / max(lo, 1e-30)) > 100)
    bins = (np.geomspace(max(lo, 1e-30), hi, nbins) if use_log
            else np.linspace(lo, hi, nbins))
    return bins, use_log, lo, hi


def yrep_empirical(pred: np.ndarray, obs_samples: np.ndarray | None,
                   seed: int = 42) -> np.ndarray | None:
    """y_rep using the *empirical* measurement noise: convolve the predictive with
    the observed bootstrap's own residual shape, rather than a lognormal/Gaussian
    refit of the CI endpoints. The obs bootstrap is the real sampling distribution
    of the observed statistic, so its centered residuals are the actual noise.

    Multiplicative (relative) residuals obs_j/median when both predictive and obs
    are strictly positive (respects positivity, natural for densities/concentr.);
    additive residuals obs_j−median otherwise. One residual drawn per predictive
    draw. Returns None when there is no usable bootstrap.
    """
    if obs_samples is None:
        return None
    pred = np.asarray(pred, dtype=float); pred = pred[np.isfinite(pred)]
    obs = np.asarray(obs_samples, dtype=float); obs = obs[np.isfinite(obs)]
    if pred.size == 0 or obs.size < 5:
        return None
    rng = np.random.default_rng(seed)
    med = float(np.median(obs))
    idx = rng.integers(0, obs.size, size=pred.size)
    if med > 0 and (obs > 0).all() and (pred > 0).all():
        return pred * (obs[idx] / med)          # multiplicative (log-space) noise
    return pred + (obs[idx] - med)              # additive noise


def pp_pvalue_two_sided(rep: np.ndarray, obs_point: float) -> float:
    """Two-sided posterior-predictive p-value: where the observed statistic falls
    in the y_rep CDF. p = 2·min(F(obs), 1−F(obs)). Small p ⇒ obs is in a tail of
    the predictive (inconsistent); p near 1 ⇒ obs is central (consistent).
    """
    rep = np.asarray(rep, dtype=float)
    rep = rep[np.isfinite(rep)]
    if rep.size == 0:
        return float("nan")
    f = float(np.mean(rep <= obs_point))
    return 2.0 * min(f, 1.0 - f)


def log_pred_density(samples: np.ndarray, obs_point: float, log_scale: bool) -> float:
    """Log predictive density of the sample set evaluated at the observed point,
    via a Gaussian KDE (on log-axis for positive multi-decade data). Used to score
    how much predictive mass sits at the observation. Returns NaN if undefined.
    """
    s = np.asarray(samples, dtype=float)
    s = s[np.isfinite(s)]
    if s.size < 5 or not np.isfinite(obs_point):
        return float("nan")
    from scipy.stats import gaussian_kde
    if log_scale:
        s = s[s > 0]
        if s.size < 5 or obs_point <= 0:
            return float("nan")
        s = np.log(s); x = np.log(obs_point)
    else:
        x = obs_point
    if np.allclose(s, s[0]):
        return float("nan")
    try:
        return float(gaussian_kde(s).logpdf(x)[0])
    except Exception:
        return float("nan")


def discover_prior_pools(ppc_files: dict[str, Path]) -> dict[str, Path]:
    """For each scenario's posterior_predictive parquet, locate the matching base
    training pool (same config hash, no _posterior_predictive_<hash> suffix) — the
    (restricted-)prior predictive samples. Columns there are positional (ts:0..N);
    callers remap them to names using the posterior parquet's ts column order.
    """
    import re
    out: dict[str, Path] = {}
    for scen, pp_path in ppc_files.items():
        pool_dir = pp_path.parent
        m = re.match(r"(.*)_posterior_predictive_[0-9a-fA-F]+$", pool_dir.name)
        if not m:
            continue
        base = pool_dir.parent / m.group(1)
        cands = sorted((base / "test_stats").glob("*/test_stats.parquet"))
        if cands:
            out[scen] = cands[0]
    return out


def null_ovl_band(pred: np.ndarray, n_obs: int, bins, n_rep: int = 300,
                  seed: int = 0) -> tuple[float, float]:
    """Null OVL band for a target whose observation is genuinely a draw from its
    own predictive. Each rep draws a surrogate 'observation' of size n_obs and a
    fresh comparison set of size n_pred, both resampled from the predictive (so
    both carry sampling noise symmetrically), and computes their OVL on the same
    bins. Returns (p5, p50) of the null OVL distribution — the bar a consistent
    target should clear, calibrated to this target's sample sizes and shape.
    """
    rng = np.random.default_rng(seed)
    pred = np.asarray(pred)
    n_pred = pred.size
    # n_obs >> a few thousand barely moves the band (n_pred dominates the noise);
    # cap for speed.
    n_obs = int(min(n_obs, 20000))
    vals = np.empty(n_rep)
    for i in range(n_rep):
        surro = rng.choice(pred, size=n_obs, replace=True)
        ref = rng.choice(pred, size=n_pred, replace=True)
        vals[i] = overlap_coefficient(ref, surro, bins)
    return float(np.percentile(vals, 5)), float(np.percentile(vals, 50))


def plot_grid(rows: list[dict], out_path: Path, title_suffix: str = "",
              ovl_threshold: float = 0.5, null_calibrated: bool = False,
              noise_convolved: bool = False, pp_alpha: float = 0.05,
              compare_prior: bool = False, empirical_noise: bool = True,
              clip_pct: float = 1.0, ncols: int = 8, sort_by: str = "scenario") -> None:
    n = len(rows)
    nrows = (n + ncols - 1) // ncols
    fig, axes = plt.subplots(nrows, ncols, figsize=(ncols * 3.0, nrows * 2.2))
    axes = axes.flatten()

    def _compute_gain(r):
        # Δlogscore at the observed value: log p_post(obs) − log p_prior(obs).
        # Replicates the per-panel gain so we can order panels before plotting.
        vals = np.asarray(r["values"], float); vals = vals[np.isfinite(vals)]
        if len(vals) == 0 or r["obs_med"] is None:
            return None
        obs_s = r.get("obs_samples")
        if obs_s is not None:
            obs_s = obs_s[np.isfinite(obs_s)]
            if obs_s.size < 2:
                obs_s = None
        def _yr(pred):
            return yrep_empirical(pred, obs_s) if empirical_noise else yrep_samples(pred, r["obs_med"], r["ci95"])
        post_y = _yr(vals); post_y = post_y if post_y is not None else vals
        prior_raw = r.get("prior_values")
        if prior_raw is None or not len(prior_raw):
            return None
        prior_raw = np.asarray(prior_raw, float); prior_raw = prior_raw[np.isfinite(prior_raw)]
        if not prior_raw.size:
            return None
        prior_y = _yr(prior_raw); prior_y = prior_y if prior_y is not None else prior_raw
        _b, use_log, _, _ = make_bins([prior_y, post_y], obs_s, clip_pct)
        lp_post = log_pred_density(post_y, r["obs_med"], use_log)
        lp_prior = log_pred_density(prior_y, r["obs_med"], use_log)
        return (lp_post - lp_prior) if (np.isfinite(lp_post) and np.isfinite(lp_prior)) else None

    if sort_by == "logprob" and compare_prior:
        gains = {id(r): _compute_gain(r) for r in rows}
        rows_sorted = sorted(rows, key=lambda r: (gains[id(r)] is None, -(gains[id(r)] or 0.0)))
    else:
        rows_sorted = sorted(rows, key=lambda r: (r["scenario"], r["target"]))

    n_green = n_red = n_gray = 0
    for i, r in enumerate(rows_sorted):
        ax = axes[i]
        vals = r["values"]
        vals = vals[np.isfinite(vals)]
        if len(vals) == 0:
            ax.set_title(f"{r['target'][:25]}\n(no PPC)", fontsize=7)
            ax.set_xticks([]); ax.set_yticks([])
            continue

        # Observed distribution = the actual bootstrap samples produced by the
        # target's own maple distribution_code (captured at collect time).
        obs_samples = r.get("obs_samples")
        if obs_samples is not None:
            obs_samples = obs_samples[np.isfinite(obs_samples)]
            if obs_samples.size < 2:
                obs_samples = None

        scen_short = {"baseline_no_treatment": "BASE",
                      "gvax_neoadjuvant_zheng2022": "GVAX",
                      "gvax_nivo_neoadjuvant_zheng2022": "GV+NV",
                      "gvax_neoadjuvant_longterm": "GVAX-LT",
                      "gvax_nivo_neoadjuvant_longterm": "GV+NV-LT",
                      "clinical_progression": "CLIN"}.get(r["scenario"], r["scenario"][:6])

        # y_rep builder: empirical (convolve with obs bootstrap residuals) or the
        # parametric add_observation_noise refit of the CI endpoints.
        def _yrep(pred):
            if empirical_noise:
                return yrep_empirical(pred, obs_samples)
            return yrep_samples(pred, r["obs_med"], r["ci95"])

        if compare_prior:
            # Prior vs posterior predictive (both noise-convolved to y_rep) with
            # the observation, colored by predictive log-score gain at the obs:
            # log p_post(obs) − log p_prior(obs). Positive ⇒ calibration predicts
            # this observable better than the prior did; negative ⇒ sacrificed.
            prior_raw = r.get("prior_values")
            _py = _yrep(vals)
            post_y = _py if _py is not None else vals
            prior_y = None
            if prior_raw is not None and len(prior_raw):
                prior_raw = np.asarray(prior_raw, float)
                prior_raw = prior_raw[np.isfinite(prior_raw)]
                if prior_raw.size:
                    prior_y = _yrep(prior_raw)
                    if prior_y is None:
                        prior_y = prior_raw
            bins, use_log, _xlo, _xhi = make_bins([prior_y, post_y], obs_samples, clip_pct)

            # Δlogscore (prior→posterior improvement) kept for annotation.
            gain = None
            if prior_y is not None and r["obs_med"] is not None:
                lp_post = log_pred_density(post_y, r["obs_med"], use_log)
                lp_prior = log_pred_density(prior_y, r["obs_med"], use_log)
                if np.isfinite(lp_post) and np.isfinite(lp_prior):
                    gain = lp_post - lp_prior
            # Color: with --noise-convolved, use the proper-PPC two-sided PP
            # p-value of the observed median against the posterior y_rep (green =
            # the obs is a plausible draw from the predictive). Otherwise color by
            # whether the posterior y_rep and observed distribution overlap (OVL).
            ovl_yrep = None
            if obs_samples is not None:
                ovl_yrep = overlap_coefficient(post_y, obs_samples, bins)
            pp = None
            if noise_convolved and r["obs_med"] is not None:
                pp = pp_pvalue_two_sided(post_y, r["obs_med"])
                if np.isfinite(pp) and pp >= pp_alpha:
                    color = "tab:green"; n_green += 1
                elif np.isfinite(pp):
                    color = "tab:red"; n_red += 1
                else:
                    color = "tab:gray"; n_gray += 1
            elif ovl_yrep is None or not np.isfinite(ovl_yrep):
                color = "tab:gray"; n_gray += 1
            elif ovl_yrep >= ovl_threshold:
                color = "tab:green"; n_green += 1
            else:
                color = "tab:red"; n_red += 1

            def _pn(a):
                h, _ = np.histogram(a, bins=bins)
                return (h / h.max()) if h.max() > 0 else h
            if prior_y is not None:
                ax.stairs(_pn(prior_y), bins, fill=True, color="tab:gray",
                          alpha=0.30, edgecolor="none")
            ax.stairs(_pn(post_y), bins, fill=True, color=color, alpha=0.55,
                      edgecolor="none")
            if obs_samples is not None:
                ax.stairs(_pn(obs_samples), bins, color="darkorange", lw=1.3, alpha=0.95)
            if use_log:
                ax.set_xscale("log")
            ax.set_xlim(_xlo, _xhi)
            if r["obs_med"] is not None:
                ax.axvline(r["obs_med"], color="black", lw=1.0)
            r["_gain"] = gain
            r["_ovl_yrep"] = ovl_yrep
            if noise_convolved and pp is not None and np.isfinite(pp):
                otag = f"p={pp:.2f}"
            else:
                otag = f"O={ovl_yrep:.2f}" if (ovl_yrep is not None and np.isfinite(ovl_yrep)) else "O=NA"
            gtag = f" Δ={gain:+.1f}" if gain is not None else ""
            ax.set_title(f"[{scen_short}] {r['target'][:22]} {otag}{gtag}", fontsize=6.5)
            ax.tick_params(labelsize=5); ax.set_yticks([])
            continue

        # The displayed predictive. In noise-convolved mode this is y_rep — the
        # raw predictive convolved with the target's observation-noise model — so
        # it carries measurement error and sits on the same footing as the data
        # (a proper posterior predictive). Otherwise it is the raw predictive.
        yrep = _yrep(vals) if noise_convolved else None
        plot_vals = yrep if yrep is not None else vals

        # Bins over a robust range: clip predictive tails to keep the bulk visible
        # (obs is never clipped).
        bins, use_log, _xlo, _xhi = make_bins([plot_vals], obs_samples, clip_pct)

        ovl = None
        fallback = False
        null_p5 = None
        pp = None
        if noise_convolved:
            # Posterior predictive check: is the observed statistic a plausible
            # draw from y_rep? Color by the two-sided PP p-value (green = obs is
            # not in a tail of the predictive, i.e. consistent).
            if r["obs_med"] is not None:
                pp = pp_pvalue_two_sided(plot_vals, r["obs_med"])
                if np.isfinite(pp) and pp >= pp_alpha:
                    color = "tab:green"; n_green += 1
                else:
                    color = "tab:red"; n_red += 1
            else:
                color = "tab:gray"; n_gray += 1
        else:
            # Color by distributional overlap (OVL) between obs bootstrap and the
            # raw predictive; null-calibrated uses each target's own null OVL p5.
            # Falls back to point-in-CI when there is no bootstrap (analytic code).
            if obs_samples is not None:
                ovl = overlap_coefficient(vals, obs_samples, bins)
                if null_calibrated and ovl is not None and np.isfinite(ovl):
                    null_p5, _ = null_ovl_band(vals, obs_samples.size, bins)
            if ovl is not None and np.isfinite(ovl):
                bar = null_p5 if (null_calibrated and null_p5 is not None) else ovl_threshold
                if ovl >= bar:
                    color = "tab:green"; n_green += 1
                else:
                    color = "tab:red"; n_red += 1
            elif r["obs_med"] is not None:
                fallback = True
                ppc_q05, ppc_q95 = np.percentile(vals, [5, 95])
                if ppc_q05 <= r["obs_med"] <= ppc_q95:
                    color = "tab:green"; n_green += 1
                else:
                    color = "tab:red"; n_red += 1
            else:
                color = "tab:gray"; n_gray += 1

        # Predictive (filled) and observed (outline), each PEAK-normalized so both
        # stay visible even when one is far narrower than the other (a tight spike
        # next to a wide predictive would otherwise flatten under shared-area
        # density). Fit quality is read from color, not relative heights.
        ph, _ = np.histogram(plot_vals, bins=bins)
        if ph.max() > 0:
            ax.stairs(ph / ph.max(), bins, fill=True, color=color,
                      alpha=0.5, edgecolor="none")
        if obs_samples is not None:
            oh, _ = np.histogram(obs_samples, bins=bins)
            if oh.max() > 0:
                ax.stairs(oh / oh.max(), bins, color="darkorange",
                          lw=1.3, alpha=0.95)
        if use_log:
            ax.set_xscale("log")
        ax.set_xlim(_xlo, _xhi)
        if r["obs_med"] is not None:
            ax.axvline(r["obs_med"], color="black", lw=1.0)
        r["_ovl"] = ovl
        r["_null_p5"] = null_p5
        r["_pp"] = pp

        if noise_convolved:
            tag = (f"  p={pp:.2f}" if (pp is not None and np.isfinite(pp)) else "  (no obs)")
        elif ovl is not None and np.isfinite(ovl):
            tag = (f"  OVL={ovl:.2f}/n{null_p5:.2f}"
                   if (null_calibrated and null_p5 is not None)
                   else f"  OVL={ovl:.2f}")
        else:
            tag = "  (CI)" if fallback else ""
        ax.set_title(f"[{scen_short}] {r['target'][:24]}{tag}", fontsize=6.5)
        ax.tick_params(labelsize=5)
        ax.set_yticks([])

    for i in range(n, len(axes)):
        axes[i].set_visible(False)

    if compare_prior:
        if noise_convolved:
            green_lab = f"consistent: PP p ≥ {pp_alpha:g} ({n_green})"
            red_lab = f"PP p < {pp_alpha:g} ({n_red})"
            color_desc = "color = posterior-predictive p-value of the observed value"
        else:
            green_lab = f"posterior y_rep ∩ obs: OVL ≥ {ovl_threshold:g} ({n_green})"
            red_lab = f"OVL < {ovl_threshold:g} ({n_red})"
            color_desc = "color = OVL(posterior y_rep, obs)"
        legend_elements = [
            plt.Rectangle((0,0), 1, 1, color="tab:gray", alpha=0.30, label="prior predictive (y_rep)"),
            plt.Rectangle((0,0), 1, 1, color="tab:green", alpha=0.55, label=green_lab),
            plt.Rectangle((0,0), 1, 1, color="tab:red", alpha=0.55, label=red_lab),
            plt.Rectangle((0,0), 1, 1, color="tab:gray", alpha=0.55, label=f"no obs/prior ({n_gray})"),
            plt.Line2D([0], [0], color="darkorange", lw=1.3, label="observed (maple bootstrap)"),
            plt.Line2D([0], [0], color="black", lw=1.0, label="observed median"),
        ]
        fig.legend(handles=legend_elements, loc="lower center", ncol=6,
                   bbox_to_anchor=(0.5, -0.01), fontsize=8)
        sort_note = " (panels ordered by Δlogscore)" if sort_by == "logprob" else ""
        title = (f"Prior → posterior predictive (both noise-convolved) vs observed; {color_desc}; "
                 f"title shows Δlogscore = log p_post(obs) − log p_prior(obs){sort_note} — "
                 f"N={len(rows[0]['values'])} draws × {len(rows)} targets")
        if title_suffix:
            title += f"  ({title_suffix})"
        fig.suptitle(title, fontsize=12, y=1.0)
        plt.tight_layout(rect=[0, 0.02, 1, 0.98])
        fig.savefig(out_path, bbox_inches="tight")
        plt.close(fig)
        print(f"  → {out_path}")
        return

    if noise_convolved:
        green_lab = f"PP p ≥ {pp_alpha:g} — obs consistent ({n_green})"
        red_lab = f"PP p < {pp_alpha:g} — obs in tail ({n_red})"
        fill_lab = "y_rep = predictive ⊛ obs-noise model"
    elif null_calibrated:
        green_lab = f"OVL ≥ null p5 — consistent ({n_green})"
        red_lab = f"OVL < null p5 — mismatch ({n_red})"
        fill_lab = "raw posterior predictive"
    else:
        green_lab = f"OVL ≥ {ovl_threshold:g} ({n_green})"
        red_lab = f"OVL < {ovl_threshold:g} ({n_red})"
        fill_lab = "raw posterior predictive"
    legend_elements = [
        plt.Rectangle((0,0), 1, 1, color="tab:green", alpha=0.5, label=green_lab),
        plt.Rectangle((0,0), 1, 1, color="tab:red", alpha=0.5, label=red_lab),
        plt.Rectangle((0,0), 1, 1, color="tab:gray", alpha=0.5, label=f"no obs ({n_gray})"),
        plt.Line2D([0], [0], color="tab:green", lw=6, alpha=0.5, label=fill_lab),
        plt.Line2D([0], [0], color="darkorange", lw=1.3, label="observed distribution (maple bootstrap)"),
        plt.Line2D([0], [0], color="black", lw=1.0, label="observed median"),
    ]
    fig.legend(handles=legend_elements, loc="lower center", ncol=6,
               bbox_to_anchor=(0.5, -0.01), fontsize=8)
    if noise_convolved:
        title = (f"Posterior predictive check — y_rep (filled, predictive ⊛ obs-noise) vs "
                 f"observed (orange); color = two-sided PP p-value — "
                 f"N={len(rows[0]['values'])} draws × {len(rows)} targets")
    else:
        title = (f"PPC densities (filled, colored by overlap OVL) vs observed bootstrap (orange) — "
                 f"N={len(rows[0]['values'])} posterior draws × {len(rows)} targets")
    if title_suffix:
        title += f"  ({title_suffix})"
    fig.suptitle(title, fontsize=12, y=1.0)
    plt.tight_layout(rect=[0, 0.02, 1, 0.98])
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    print(f"  → {out_path}")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--repo-root", type=Path, default=Path.cwd(),
                    help="Worktree root containing calibration_targets/ "
                         "(default: cwd; set when running cross-worktree)")
    ap.add_argument("--run-dir", type=Path, default=None,
                    help="SBI run directory (default: <repo-root>/figures/sbi_multi/)")
    ap.add_argument("--cache-root", type=Path, default=None,
                    help="PPC pool cache root (default: <repo-root>/cache/sbi_simulations/)")
    ap.add_argument("--output", type=Path, default=None,
                    help="Output stem (writes <stem>.pdf and <stem>.svg). "
                         "Default: <run-dir>/ppc_grid_<date>.{pdf,svg}")
    ap.add_argument("--png", action="store_true",
                    help="Also write PNG at 120 dpi (for quick eyeballing).")
    ap.add_argument("--title-suffix", default="",
                    help="Optional suffix appended to the figure title.")
    ap.add_argument("--ovl-threshold", type=float, default=0.5,
                    help="Overlap-coefficient threshold for green/red panel color (default 0.5). "
                         "Ignored when --null-calibrated is set.")
    ap.add_argument("--null-calibrated", action="store_true",
                    help="Color by each target's own null OVL band (overlap expected if obs were a "
                         "true draw from the predictive) instead of a fixed threshold. Green = OVL "
                         "clears the null p5; red = below it. Strict consistency verdict.")
    ap.add_argument("--noise-convolved", action="store_true",
                    help="Proper posterior predictive check: fill with y_rep (raw predictive ⊛ the "
                         "target's observation-noise model, matching the SBI workflow's "
                         "add_observation_noise) and color by the two-sided PP p-value of the "
                         "observed median. The theoretically-grounded mode (compares like with like).")
    ap.add_argument("--pp-alpha", type=float, default=0.05,
                    help="PP p-value cutoff for green/red in --noise-convolved mode (default 0.05).")
    ap.add_argument("--compare-prior", action="store_true",
                    help="Overlay the prior predictive (from the base training pool) and the "
                         "posterior predictive (both as y_rep) with the observation, colored by "
                         "OVL(posterior y_rep, obs); Δlogscore (prior→posterior gain) shown in the "
                         "title. The view that shows whether calibration helped AND whether the "
                         "posterior actually overlaps the data.")
    ap.add_argument("--clip-percentile", type=float, default=1.0,
                    help="Clip predictive/prior tails to [P, 100-P] percentiles when setting the "
                         "x-axis/bins, so heavy tails don't squash the bulk into one bin (default 1.0 "
                         "= [1,99]). The observed distribution is never clipped. Set 0 to disable.")
    ap.add_argument("--ncols", type=int, default=8,
                    help="Number of panel columns in the grid (default 8). Increase for a "
                         "wider landscape layout that fits a 16:9 slide.")
    ap.add_argument("--scenarios", nargs="+", default=None,
                    help="Keep only targets from these scenarios (exact match on the "
                         "scenario name). Use to split a large grid across slides.")
    ap.add_argument("--sort-by", choices=["scenario", "logprob"], default="scenario",
                    help="Panel order: 'scenario' (default) or 'logprob' = by Δlogscore "
                         "(prior→posterior log-probability gain at the observed value, "
                         "largest first). 'logprob' requires --compare-prior.")
    ap.add_argument("--parametric-noise", action="store_true",
                    help="Opt OUT of the default empirical noise: use the parametric "
                         "lognormal/Gaussian refit of the CI endpoints (add_observation_noise) "
                         "instead of convolving with the observed bootstrap's own residual shape. "
                         "Empirical is the default (faithful to the real measurement-noise shape); "
                         "parametric only matches when the bootstrap is log-symmetric.")
    args = ap.parse_args()

    if args.run_dir is None:
        args.run_dir = args.repo_root / "figures" / "sbi_multi"
    if args.cache_root is None:
        args.cache_root = args.repo_root / "cache" / "sbi_simulations"
    if args.output is None:
        args.output = args.run_dir / f"ppc_grid_{date.today().isoformat()}"

    print(f"=== plot_ppc_grid ===")
    print(f"  run dir:    {args.run_dir}")
    print(f"  cache root: {args.cache_root}")
    print(f"  output:     {args.output}.{{pdf,svg}}")

    # Scope cache discovery to scenarios actually in this run, so we don't
    # mix stale cross-run PPC parquets (e.g., a clinical_progression pool
    # from 4 days ago when today's run only had 3 scenarios).
    allowed = scenarios_in_run(args.run_dir)
    if allowed is None:
        print(f"  WARN: no predictive_summary.csv at {args.run_dir} — "
              f"discovering all scenario PPC parquets from cache "
              f"(may mix cross-run data; use --run-dir to scope).",
              file=sys.stderr)
    else:
        print(f"  run scenarios (from predictive_summary.csv): {sorted(allowed)}")

    max_mtime = None
    summ = args.run_dir / "predictive_summary.csv"
    if summ.exists():
        max_mtime = summ.stat().st_mtime
        from datetime import datetime
        print(f"  filtering PPC parquets to mtime ≤ {datetime.fromtimestamp(max_mtime):%Y-%m-%d %H:%M}"
              " (run's predictive_summary timestamp + 10 min buffer)")
    ppc_files = discover_ppc_parquets(args.cache_root,
                                      allowed_scenarios=allowed,
                                      max_mtime=max_mtime)
    if not ppc_files:
        print(f"ERROR: no PPC parquets found under {args.cache_root}"
              f"{' for run scenarios' if allowed else ''}",
              file=sys.stderr)
        return 1
    print(f"  found PPC parquets for {len(ppc_files)} scenarios:")
    for scen, path in ppc_files.items():
        print(f"    {scen}: {path.relative_to(args.cache_root)}")

    prior_files = None
    if args.compare_prior:
        prior_files = discover_prior_pools(ppc_files)
        if prior_files:
            print(f"  prior (base training) pools for {len(prior_files)} scenarios:")
            for scen, p in prior_files.items():
                print(f"    {scen}: {p.relative_to(args.cache_root)}")
        else:
            print("  WARN: --compare-prior set but no base training pools found; "
                  "panels will show no prior.", file=sys.stderr)

    rows = collect_data(ppc_files, args.repo_root, prior_files=prior_files)
    if args.scenarios:
        keep = set(args.scenarios)
        rows = [r for r in rows if r["scenario"] in keep]
        print(f"  filtered to scenarios {sorted(keep)}: {len(rows)} targets")
    n_with_obs = sum(1 for r in rows if r["obs_med"] is not None)
    n_boot = sum(1 for r in rows if r.get("obs_samples") is not None)
    print(f"\n  loaded {len(rows)} targets ({n_with_obs} with observed values, "
          f"{n_boot} with maple bootstrap obs distribution)")
    if args.compare_prior:
        n_prior = sum(1 for r in rows if r.get("prior_values") is not None)
        print(f"  {n_prior} targets with a prior predictive")
    orphans = [r["target"] for r in rows if not r["yaml_found"]]
    if orphans:
        print(f"  orphans (no YAML found): {orphans}")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    empirical_noise = not args.parametric_noise
    ts = args.title_suffix
    if args.noise_convolved or args.compare_prior:
        label = "[empirical noise]" if empirical_noise else "[parametric noise]"
        ts = (ts + "  " if ts else "") + label
    pg_kw = dict(title_suffix=ts, ovl_threshold=args.ovl_threshold,
                 null_calibrated=args.null_calibrated,
                 noise_convolved=args.noise_convolved, pp_alpha=args.pp_alpha,
                 compare_prior=args.compare_prior, empirical_noise=empirical_noise,
                 clip_pct=args.clip_percentile, ncols=args.ncols, sort_by=args.sort_by)
    plot_grid(rows, Path(f"{args.output}.pdf"), **pg_kw)
    plot_grid(rows, Path(f"{args.output}.svg"), **pg_kw)
    if args.png:
        out_png = Path(f"{args.output}.png")
        plot_grid(rows, out_png, **pg_kw)

    # Summary (rows carry _ovl / _pp / _gain after plot_grid)
    if args.compare_prior:
        gain_by = {f"[{r['scenario'][:5]}] {r['target']}": r.get("_gain") for r in rows}
        o = [(f"[{r['scenario'][:5]}] {r['target']}", r.get("_ovl_yrep"))
             for r in rows if r.get("_ovl_yrep") is not None and np.isfinite(r.get("_ovl_yrep"))]
        o.sort(key=lambda t: t[1])
        if o:
            n_lo = sum(1 for _, v in o if v < args.ovl_threshold)
            print(f"\n  Compare-prior summary ({len(o)} targets): "
                  f"median OVL(posterior y_rep, obs)={np.median([v for _, v in o]):.2f}, "
                  f"{n_lo} below threshold {args.ovl_threshold:g}")
            print("  worst posterior y_rep ∩ obs overlap (OVL; Δlogscore shown too):")
            for name, v in o[:15]:
                gn = gain_by.get(name)
                gtag = f"  Δ={gn:+.2f}" if gn is not None and np.isfinite(gn) else ""
                print(f"    OVL={v:.2f}{gtag}  {name}")
        return 0

    if args.noise_convolved:
        pp_scored = [(f"[{r['scenario'][:5]}] {r['target']}", r.get("_pp"))
                     for r in rows if r.get("_pp") is not None and np.isfinite(r.get("_pp"))]
        pp_scored.sort(key=lambda t: t[1])
        if pp_scored:
            n_fail = sum(1 for _, p in pp_scored if p < args.pp_alpha)
            print(f"\n  PP-check summary ({len(pp_scored)} targets, noise-convolved y_rep): "
                  f"median p={np.median([p for _, p in pp_scored]):.2f}, "
                  f"{n_fail} below alpha={args.pp_alpha:g} (obs in tail)")
            print("  worst (lowest PP p-value):")
            for name, p in pp_scored[:18]:
                print(f"    p={p:.3f}  {name}")
        return 0

    scored = [(f"[{r['scenario'][:5]}] {r['target']}", r.get("_ovl"))
              for r in rows if r.get("_ovl") is not None and np.isfinite(r.get("_ovl"))]
    scored.sort(key=lambda t: t[1])
    if scored:
        if args.null_calibrated:
            by_name = {f"[{r['scenario'][:5]}] {r['target']}": r.get("_null_p5") for r in rows}
            n_fail = sum(1 for name, o in scored
                         if by_name.get(name) is not None and o < by_name[name])
            print(f"\n  OVL summary ({len(scored)} targets w/ bootstrap obs, null-calibrated): "
                  f"median OVL={np.median([s[1] for s in scored]):.2f}, "
                  f"{n_fail} below their null p5 (mismatch)")
            print("  worst (OVL vs null p5):")
            for name, ovl in scored[:18]:
                np5 = by_name.get(name)
                print(f"    OVL={ovl:.2f}  null_p5={np5:.2f}  {name}" if np5 is not None
                      else f"    OVL={ovl:.2f}  {name}")
        else:
            below = [s for s in scored if s[1] < args.ovl_threshold]
            print(f"\n  OVL summary ({len(scored)} targets w/ bootstrap obs): "
                  f"median={np.median([s[1] for s in scored]):.2f}, "
                  f"{len(below)} below threshold {args.ovl_threshold:g}")
            print("  worst-overlap targets:")
            for name, ovl in scored[:18]:
                print(f"    {ovl:.2f}  {name}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
