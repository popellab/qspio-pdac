"""Posterior-predictive histogram grid across all calibration targets in a run.

For each calibration target in an SBI run dir, reads N posterior-predictive
draws from the cached test_stats.parquet, convolves them with the target's
empirical observation-noise model to form y_rep, and plots the y_rep density
(filled) with the **observed distribution** overlaid (darkorange step density)
plus the observed median line. The observed distribution is the actual
**bootstrap sample set produced by the target's own maple distribution_code**
— captured by intercepting the np.median/percentile reductions the code runs on
its samples (see maple_bootstrap_samples). Analytic codes that never sample show
no orange curve (median line only).

Panel fill color = the **location-consistency offset** Δloc = Φ⁻¹(P(pred>obs))
between the raw predictive draws and the observed bootstrap, in COMBINED σ
(predictive parameter-uncertainty + observed sampling uncertainty), log-space for
positive multi-decade observables. This is the Mann-Whitney location test: it is
the correct misspecification metric for the point-posterior stage because it is
robust to the predictive's honest parameter-uncertainty width (no population scale
has been inferred, so a wide-but-centered predictive must read as consistent) and
weights the offset by both sides' uncertainty. Green when |Δloc| ≤ --threshold σ;
red beyond; gray when the target has no observed bootstrap. The width-sensitive
Wasserstein-1 distance is still computed as a secondary reference (r["_wass"]).

Convolving with the observation-noise model first makes the two distributions
commensurable: y_rep and the obs bootstrap both answer "what would a study like
this measure?".

The (restricted-)prior predictive from the base training pool is overlaid in gray
behind the posterior y_rep (both convolved with the same noise), and each panel
title shows Δ = log p_post(obs) − log p_prior(obs) — positive when calibration
sharpened the fit at the observed value, negative when it sacrificed it. Pass
--no-prior for posterior-vs-data only.

Discovers PPC parquets by globbing the run dir's manifest or cache root.
Vector output (PDF + SVG); PNG optional.

Usage:
    # Default run dir is figures/sbi_multi/, latest PPC pool:
    python scripts/plot_ppc_grid.py

    # Pick a specific run dir:
    python scripts/plot_ppc_grid.py --run-dir figures/sbi_tpex_full

    # Pick a specific output stem (writes <stem>.pdf and <stem>.svg):
    python scripts/plot_ppc_grid.py --output figures/sbi_multi/ppc_grid_post_fix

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
    "gvax_nivo_urelumab_neoadjuvant_heumann2023": ["gvax_nivo_urelumab_neoadjuvant", "gvax_nivo_neoadjuvant", "mechanistic/gvax_nivo_neoadjuvant"],
    "gvax_neoadjuvant_longterm": ["gvax_neoadjuvant", "mechanistic/gvax_neoadjuvant_longterm"],
    "gvax_nivo_neoadjuvant_longterm": ["gvax_nivo_neoadjuvant", "mechanistic/gvax_nivo_neoadjuvant_longterm"],
    "clinical_progression": ["clinical_progression", "mechanistic/clinical_progression"],
}

SCEN_SHORT = {
    "baseline_no_treatment": "BASE",
    "gvax_neoadjuvant_zheng2022": "GVAX",
    "gvax_nivo_neoadjuvant_zheng2022": "GV+NV",
    "gvax_nivo_urelumab_neoadjuvant_heumann2023": "UREL",
    "gvax_neoadjuvant_longterm": "GVAX-LT",
    "gvax_nivo_neoadjuvant_longterm": "GV+NV-LT",
    "clinical_progression": "CLIN",
    "_cross_scenario": "XSCN",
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


def load_target_median(yaml_path: Path) -> float | None:
    d = yaml.safe_load(yaml_path.read_text())
    em = d.get("empirical_data", {}) or {}
    med = em.get("median")
    if isinstance(med, list) and med:
        med = med[0]
    return float(med) if med is not None else None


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
    df = pd.read_csv(summ)
    return set(df["observable"].apply(lambda x: x.split("/")[0]).unique())


def cross_scenario_obs_names(run_dir: Path) -> list[str]:
    """Stat names under the virtual _cross_scenario group in predictive_summary.csv.
    These are computed in the per-scenario *training* pools (so they shift the base
    pool's positional column indices) but absent from the per-scenario PPC pools.
    """
    summ = run_dir / "predictive_summary.csv"
    if not summ.exists():
        return []
    df = pd.read_csv(summ)
    return sorted({o.split("/", 1)[1] for o in df["observable"]
                   if isinstance(o, str) and o.startswith("_cross_scenario/")})


def base_position_map(obs_names: list[str], prior_ts_count: int,
                      extra_obs_names: list[str] | None) -> list[int] | None:
    """Map each posterior observable (by name, in parquet order) to its positional
    index in the base (training) pool, whose ts columns are positional (ts:0..N)
    and sorted by stat name.

    When the base pool carries the same N stats, the map is the identity. When it
    carries extra stats absent from the posterior-predictive pool (the cross-scenario
    invariance stat is computed during training but not in the per-scenario PPC
    pool), those extras shift the positional indices — and because the order is
    sorted, an extra can land in the *middle*, not just the end. Reconstruct the
    base order as sorted(posterior names + extras) and self-validate: dropping the
    extras from that sorted list must reproduce the posterior order exactly. If it
    does, base ts:<full.index(name)> is the right column; if not (or no extras
    given), return None so the caller skips the prior for this scenario rather than
    risk a silent one-column misalignment.
    """
    n = len(obs_names)
    if prior_ts_count == n:
        return list(range(n))
    k = prior_ts_count - n
    if k <= 0 or not extra_obs_names or k > len(extra_obs_names):
        return None
    from itertools import combinations
    for extras in combinations(sorted(extra_obs_names), k):
        full = sorted(list(obs_names) + list(extras))
        ex = set(extras)
        if [nm for nm in full if nm not in ex] == list(obs_names):
            return [full.index(nm) for nm in obs_names]
    return None


def collect_data(ppc_files: dict[str, Path], repo_root: Path,
                 prior_files: dict[str, Path] | None = None,
                 extra_obs_names: list[str] | None = None) -> list[dict]:
    rows = []
    for scen, ppc_path in ppc_files.items():
        df = pd.read_parquet(ppc_path)
        obs_cols = [c for c in df.columns if c.startswith("ts:")]
        obs_names = [c[3:] for c in obs_cols]
        # Prior pool (optional). Post-targets-contract pools name their columns
        # ts:<stat> exactly as the posterior pool does, so match by name — no
        # alignment to get wrong. Legacy pools carry positional ts:0..N (sorted
        # by stat name) and still need base_position_map.
        prior_df = None
        base_pos = None
        prior_by_name = False
        if prior_files and scen in prior_files:
            try:
                prior_df = pd.read_parquet(prior_files[scen])
                prior_ts = [c for c in prior_df.columns if c.startswith("ts:")]
                if set(obs_names) <= {c[3:] for c in prior_ts}:
                    prior_by_name = True
                else:
                    base_pos = base_position_map(obs_names, len(prior_ts), extra_obs_names)
                    if base_pos is None:
                        prior_df = None  # column sets can't be aligned; skip prior here
            except Exception:
                prior_df = None
        for idx, col in enumerate(obs_cols):
            obs_name = col[3:]
            ypath = get_target_yaml(scen, obs_name, repo_root)
            med = None
            obs_samples = None
            if ypath is not None:
                try:
                    med = load_target_median(ypath)
                except Exception:
                    pass
                obs_samples = maple_bootstrap_samples(ypath)
            vals = pd.to_numeric(df[col], errors="coerce").dropna()
            prior_vals = None
            if prior_df is not None:
                pcol = f"ts:{obs_name}" if prior_by_name else f"ts:{base_pos[idx]}"
                prior_vals = pd.to_numeric(prior_df[pcol], errors="coerce").dropna().values
            rows.append({
                "scenario": scen,
                "target": obs_name,
                "values": vals.values,
                "prior_values": prior_vals,
                "obs_med": med,
                "obs_samples": obs_samples,
                "yaml_found": ypath is not None,
            })
    return rows


def make_bins(plot_arrays: list, obs: np.ndarray | None, clip_pct: float,
              nbins: int = 40):
    """Build histogram bins over a robust range. The predictive arrays are clipped
    to [clip_pct, 100-clip_pct] percentiles so a few extreme-tail draws don't
    stretch the axis and collapse the bulk into one bin; the observed distribution
    is never clipped (it is the reference). Returns (bins, use_log, lo, hi).
    use_log is decided on full positivity and a >100x clipped span.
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
    the observed bootstrap's own residual shape. The obs bootstrap is the real
    sampling distribution of the observed statistic, so its centered residuals are
    the actual noise.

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


def wasserstein_standardized(rep: np.ndarray,
                             obs_samples: np.ndarray | None) -> float | None:
    """Wasserstein-1 distance between y_rep and the observed bootstrap, in units of
    the observed distribution's own sigma. Computed in log space when both sample
    sets are strictly positive (natural for densities/concentrations spanning
    decades), else in raw space. Standardizing by the obs scale makes the distance
    comparable across targets with wildly different magnitudes/units — a target
    sitting 7 obs-σ away reads the same whether it's a cell density or a fold-change.

    Unlike an overlap coefficient it is NOT penalized by honest posterior width (a
    wide-but-centered y_rep still scores ~0); unlike a PP p-value it reports
    magnitude, not just in-tail/not. Lower = the predictive sits closer to the data.
    Returns None when there is no usable bootstrap.
    """
    if obs_samples is None:
        return None
    rep = np.asarray(rep, dtype=float); rep = rep[np.isfinite(rep)]
    obs = np.asarray(obs_samples, dtype=float); obs = obs[np.isfinite(obs)]
    if rep.size == 0 or obs.size < 5:
        return None
    if (rep > 0).all() and (obs > 0).all():
        rep, obs = np.log(rep), np.log(obs)
    mu = float(np.median(obs)); sd = float(np.std(obs))
    if not np.isfinite(sd) or sd <= 0:
        iqr = float(np.subtract(*np.percentile(obs, [75, 25])))
        sd = iqr / 1.349 if iqr > 0 else 1.0
    from scipy.stats import wasserstein_distance
    return float(wasserstein_distance((rep - mu) / sd, (obs - mu) / sd))


def location_consistency_z(rep: np.ndarray,
                           obs_samples: np.ndarray | None) -> float | None:
    """Signed location offset between the predictive and the observed bootstrap,
    in COMBINED-sigma units — the default misspecification metric for the
    point-posterior stage.

    Mann-Whitney common-language effect size P(rep > obs) mapped through the
    probit Phi^-1. For r~N(mu_r, s_r^2), o~N(mu_o, s_o^2),
    P(r>o) = Phi((mu_r - mu_o) / sqrt(s_r^2 + s_o^2)), so

        z_loc = Phi^-1(P(rep>obs)) = (mu_r - mu_o) / sqrt(s_r^2 + s_o^2)

    is the location gap measured in the combined (predictive parameter-uncertainty
    + observed sampling) uncertainty. Two properties this is chosen for:

    - At matched location z_loc = 0 for ANY s_r, s_o — so the predictive's honest
      parameter-uncertainty width is NOT penalized (we have not inferred a
      population scale, so a wide-but-centered predictive must read as consistent).
      This is the location-only Mann-Whitney test, not a full-distribution distance
      (Wasserstein/energy/MMD), which would flag the honest degeneracy width.
    - Both uncertainties enter the denominator, so a loosely-measured observable
      (large s_o) and a degenerate-wide prediction (large s_r) are both forgiven.

    Reported as the draw-count-invariant EFFECT SIZE (z_loc), not the raw
    Mann-Whitney p-value — the p-value is confounded by our arbitrary predictive-
    and bootstrap-draw counts. Computed on the RAW predictive draws (not the
    noise-convolved y_rep) so the observation's measurement noise — already carried
    by the obs bootstrap — is not double-counted on the predictive side. Log space
    when both strictly positive (symmetric there, so it is a clean location test).
    Positive => predictive sits above the observation. None if no usable bootstrap.
    """
    if obs_samples is None:
        return None
    rep = np.asarray(rep, dtype=float); rep = rep[np.isfinite(rep)]
    obs = np.asarray(obs_samples, dtype=float); obs = obs[np.isfinite(obs)]
    if rep.size < 5 or obs.size < 5:
        return None
    if (rep > 0).all() and (obs > 0).all():
        rep, obs = np.log(rep), np.log(obs)
    from scipy.stats import mannwhitneyu, norm
    try:
        U = mannwhitneyu(rep, obs, alternative="two-sided").statistic
    except ValueError:
        return None
    p_gt = U / (rep.size * obs.size)          # P(rep > obs); ties ~0 for continuous
    p_gt = min(max(p_gt, 1e-6), 1.0 - 1e-6)
    return float(norm.ppf(p_gt))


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
    collect_data remaps them to names using the posterior parquet's ts column order.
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


def plot_grid(rows: list[dict], out_path: Path, title_suffix: str = "",
              threshold: float = 2.0, clip_pct: float = 1.0, ncols: int = 8,
              show_prior: bool = True) -> None:
    n = len(rows)
    nrows = (n + ncols - 1) // ncols
    fig, axes = plt.subplots(nrows, ncols, figsize=(ncols * 3.0, nrows * 2.2))
    axes = axes.flatten()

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

        scen_short = SCEN_SHORT.get(r["scenario"], r["scenario"][:6])

        # Posterior y_rep = raw predictive convolved with the target's empirical
        # observation-noise model, so it sits on the same footing as the data.
        yrep = yrep_empirical(vals, obs_samples)
        post_y = yrep if yrep is not None else vals

        # Prior predictive (optional gray overlay), convolved with the same noise
        # so prior and posterior y_rep are on identical footing.
        prior_y = None
        if show_prior:
            prior_raw = r.get("prior_values")
            if prior_raw is not None and len(prior_raw):
                prior_raw = np.asarray(prior_raw, float); prior_raw = prior_raw[np.isfinite(prior_raw)]
                if prior_raw.size:
                    _p = yrep_empirical(prior_raw, obs_samples)
                    prior_y = _p if _p is not None else prior_raw

        # Bins over a robust range: clip predictive tails to keep the bulk visible
        # (obs is never clipped). Prior included so the gray stays on-axis.
        bins, use_log, _xlo, _xhi = make_bins([prior_y, post_y], obs_samples, clip_pct)

        # Color = location-consistency offset z_loc = Φ⁻¹(P(rep>obs)) between the
        # RAW predictive draws and the observed bootstrap, in COMBINED (predictive
        # + observed-sampling) σ. Mann-Whitney location test — robust to the
        # predictive's honest parameter-uncertainty width (no population scale was
        # inferred), sensitive only to a genuine location offset. Green within
        # `threshold` σ; red beyond; gray no bootstrap. Wasserstein is still
        # computed as a secondary (width-sensitive) reference.
        zloc = location_consistency_z(vals, obs_samples) if obs_samples is not None else None
        wass = wasserstein_standardized(post_y, obs_samples) if obs_samples is not None else None
        if zloc is not None and np.isfinite(zloc):
            if abs(zloc) <= threshold:
                color = "tab:green"; n_green += 1
            else:
                color = "tab:red"; n_red += 1
        else:
            color = "tab:gray"; n_gray += 1

        # Δlogscore = log p_post(obs) − log p_prior(obs): how much better the
        # posterior predictive places the observed value than the prior did.
        # Positive ⇒ calibration sharpened the fit at the obs; negative ⇒ sacrificed.
        gain = None
        if prior_y is not None and r["obs_med"] is not None:
            lp_post = log_pred_density(post_y, r["obs_med"], use_log)
            lp_prior = log_pred_density(prior_y, r["obs_med"], use_log)
            if np.isfinite(lp_post) and np.isfinite(lp_prior):
                gain = lp_post - lp_prior

        # Prior (gray), posterior y_rep (colored), observed (orange) — each
        # PEAK-normalized so all three stay visible regardless of relative width.
        def _pn(a):
            h, _ = np.histogram(a, bins=bins)
            return (h / h.max()) if h.max() > 0 else h
        if prior_y is not None:
            ax.stairs(_pn(prior_y), bins, fill=True, color="tab:gray",
                      alpha=0.30, edgecolor="none")
        ax.stairs(_pn(post_y), bins, fill=True, color=color, alpha=0.55, edgecolor="none")
        if obs_samples is not None:
            ax.stairs(_pn(obs_samples), bins, color="darkorange", lw=1.3, alpha=0.95)
        if use_log:
            ax.set_xscale("log")
        ax.set_xlim(_xlo, _xhi)
        if r["obs_med"] is not None:
            ax.axvline(r["obs_med"], color="black", lw=1.0)
        r["_wass"] = wass
        r["_zloc"] = zloc
        r["_gain"] = gain

        ztag = (f"  Δloc={zloc:+.1f}σ" if (zloc is not None and np.isfinite(zloc))
                else "  (no obs)")
        gtag = f" Δ={gain:+.1f}" if gain is not None else ""
        ax.set_title(f"[{scen_short}] {r['target'][:22]}{ztag}{gtag}", fontsize=6.5)
        ax.tick_params(labelsize=5)
        ax.set_yticks([])

    for i in range(n, len(axes)):
        axes[i].set_visible(False)

    legend_elements = [
        plt.Rectangle((0, 0), 1, 1, color="tab:gray", alpha=0.30, label="prior predictive (y_rep)"),
        plt.Rectangle((0, 0), 1, 1, color="tab:green", alpha=0.55,
                      label=f"|Δloc| ≤ {threshold:g}σ — location consistent ({n_green})"),
        plt.Rectangle((0, 0), 1, 1, color="tab:red", alpha=0.55,
                      label=f"|Δloc| > {threshold:g}σ — location off ({n_red})"),
        plt.Rectangle((0, 0), 1, 1, color="tab:gray", alpha=0.55, label=f"no obs ({n_gray})"),
        plt.Line2D([0], [0], color="darkorange", lw=1.3, label="observed distribution (maple bootstrap)"),
        plt.Line2D([0], [0], color="black", lw=1.0, label="observed median"),
    ]
    fig.legend(handles=legend_elements, loc="lower center", ncol=6,
               bbox_to_anchor=(0.5, -0.01), fontsize=8)
    title = (f"Prior (gray) → posterior y_rep (filled, predictive ⊛ obs-noise) vs observed "
             f"(orange); color = location offset Δloc = Φ⁻¹(P(pred>obs)) in combined σ "
             f"(Mann-Whitney, width-robust; |Δloc|≤{threshold:g}σ green); "
             f"title Δ = log p_post(obs) − log p_prior(obs) — "
             f"N={len(rows[0]['values'])} draws × {len(rows)} targets")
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
    ap.add_argument("--threshold", type=float, default=2.0,
                    help="combined-σ location offset |Δloc| below which a panel is green (default 2.0).")
    ap.add_argument("--clip-percentile", type=float, default=1.0,
                    help="Clip predictive tails to [P, 100-P] percentiles when setting the "
                         "x-axis/bins, so heavy tails don't squash the bulk into one bin (default 1.0 "
                         "= [1,99]). The observed distribution is never clipped. Set 0 to disable.")
    ap.add_argument("--ncols", type=int, default=8,
                    help="Number of panel columns in the grid (default 8). Increase for a "
                         "wider landscape layout that fits a 16:9 slide.")
    ap.add_argument("--scenarios", nargs="+", default=None,
                    help="Keep only targets from these scenarios (exact match on the "
                         "scenario name). Use to split a large grid across slides.")
    ap.add_argument("--no-prior", action="store_true",
                    help="Skip the prior-predictive overlay and Δlogscore (posterior y_rep "
                         "vs observed only). By default the base training pool is overlaid "
                         "in gray and the title shows Δ = log p_post(obs) − log p_prior(obs).")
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
    if not args.no_prior:
        prior_files = discover_prior_pools(ppc_files)
        if prior_files:
            print(f"  prior (base training) pools for {len(prior_files)} scenarios:")
            for scen, p in prior_files.items():
                print(f"    {scen}: {p.relative_to(args.cache_root)}")
        else:
            print("  WARN: no base training pools found; prior overlay/Δlogscore disabled.",
                  file=sys.stderr)

    extra_names = cross_scenario_obs_names(args.run_dir) if not args.no_prior else None
    rows = collect_data(ppc_files, args.repo_root, prior_files=prior_files,
                        extra_obs_names=extra_names)
    if args.scenarios:
        keep = set(args.scenarios)
        rows = [r for r in rows if r["scenario"] in keep]
        print(f"  filtered to scenarios {sorted(keep)}: {len(rows)} targets")
    n_with_obs = sum(1 for r in rows if r["obs_med"] is not None)
    n_boot = sum(1 for r in rows if r.get("obs_samples") is not None)
    print(f"\n  loaded {len(rows)} targets ({n_with_obs} with observed values, "
          f"{n_boot} with maple bootstrap obs distribution)")
    if not args.no_prior:
        n_prior = sum(1 for r in rows if r.get("prior_values") is not None)
        print(f"  {n_prior} targets with a prior predictive overlay")
    orphans = [r["target"] for r in rows if not r["yaml_found"]]
    if orphans:
        print(f"  orphans (no YAML found): {orphans}")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    pg_kw = dict(title_suffix=args.title_suffix, threshold=args.threshold,
                 clip_pct=args.clip_percentile, ncols=args.ncols,
                 show_prior=not args.no_prior)
    plot_grid(rows, Path(f"{args.output}.pdf"), **pg_kw)
    plot_grid(rows, Path(f"{args.output}.svg"), **pg_kw)
    if args.png:
        plot_grid(rows, Path(f"{args.output}.png"), **pg_kw)

    # Summary: targets ranked by location offset (farthest first). Signed Δloc;
    # positive = predictive sits above the observation.
    z_scored = [(f"[{r['scenario'][:5]}] {r['target']}", r.get("_zloc"))
                for r in rows if r.get("_zloc") is not None and np.isfinite(r.get("_zloc"))]
    z_scored.sort(key=lambda t: abs(t[1]), reverse=True)
    if z_scored:
        allz = [abs(z) for _, z in z_scored]
        n_far = sum(1 for z in allz if z > args.threshold)
        print(f"\n  Location-offset summary ({len(z_scored)} targets, combined-σ, "
              f"Mann-Whitney): median |Δloc|={np.median(allz):.2f}σ  "
              f"mean={np.mean(allz):.2f}σ, {n_far} beyond {args.threshold:g}σ")
        print("  farthest (largest |Δloc|):")
        for name, z in z_scored[:18]:
            print(f"    Δloc={z:+.2f}σ  {name}")

    if not args.no_prior:
        g_scored = [(f"[{r['scenario'][:5]}] {r['target']}", r.get("_gain"))
                    for r in rows if r.get("_gain") is not None and np.isfinite(r.get("_gain"))]
        if g_scored:
            g_scored.sort(key=lambda t: t[1])
            allg = [g for _, g in g_scored]
            print(f"\n  Δlogscore summary ({len(g_scored)} targets): median Δ={np.median(allg):+.2f} "
                  f"(log p_post(obs) − log p_prior(obs); + = posterior sharper at obs)")
            print("  biggest sacrifices (Δ<0):")
            for name, g in g_scored[:6]:
                print(f"    Δ={g:+.2f}  {name}")
            print("  biggest gains (Δ>0):")
            for name, g in g_scored[-6:][::-1]:
                print(f"    Δ={g:+.2f}  {name}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
