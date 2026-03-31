#!/usr/bin/env python3
"""Parameter coverage audit for PDAC QSP model.

Auto-detects available data and reports:
- Stage 0: Prior coverage, submodel target coverage, PRCC-weighted priority
- Stage 1: Submodel posterior contraction (when inference results exist)
- Stage 2: NPE posterior shifts vs submodel posteriors (when SBI results exist)

Usage:
    python scripts/parameter_audit.py
    python scripts/parameter_audit.py --output notes/calibration/parameter_audit_report.md
"""

import argparse
import csv
import json
import re
from collections import defaultdict
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parent.parent
PRIORS_CSV = ROOT / "parameters" / "pdac_priors.csv"
CROSS_MODEL_CSV = ROOT / "parameters" / "cross_model_parameters.csv"
SUBMODEL_DIR = ROOT / "calibration_targets" / "submodel_targets"
PARAM_GROUPS = SUBMODEL_DIR / "parameter_groups.yaml"
PRCC_CSV = ROOT / "results" / "prcc_sensitivity" / "aggregate_parameter_ranking.csv"
SUBMODEL_PRIORS = SUBMODEL_DIR / "submodel_priors.yaml"
COMPARE_RESULTS = SUBMODEL_DIR / "compare_inference_results.yaml"
COMPARE_CACHE = SUBMODEL_DIR / ".compare_cache"
SBI_DIR = ROOT / "figures"


# ---------------------------------------------------------------------------
# Data loaders
# ---------------------------------------------------------------------------


def load_priors(path: Path) -> dict:
    """Load pdac_priors.csv → {name: {median, sigma, mu, units, distribution}}."""
    params = {}
    with open(path) as f:
        reader = csv.reader(f)
        for row in reader:
            if len(row) < 6 or not row[0].strip():
                continue
            name = row[0].strip()
            try:
                median = float(row[1])
                mu = float(row[4])
                sigma = float(row[5])
            except (ValueError, IndexError):
                continue
            params[name] = {
                "median": median,
                "units": row[2].strip(),
                "distribution": row[3].strip(),
                "mu": mu,
                "sigma": sigma,
            }
    return params


def load_submodel_targets(submodel_dir: Path) -> dict:
    """Scan submodel target YAMLs → {param_name: [target_ids]}."""
    coverage = defaultdict(list)
    for yaml_path in sorted(submodel_dir.glob("*_deriv*.yaml")):
        try:
            with open(yaml_path) as f:
                data = yaml.safe_load(f)
        except Exception:
            continue
        if not data or "calibration" not in data:
            continue
        target_id = data.get("target_id", yaml_path.stem)
        for p in data["calibration"].get("parameters", []):
            name = p.get("name", "")
            if not p.get("nuisance", False) and name:
                coverage[name].append(target_id)
    return dict(coverage)


def load_parameter_groups(path: Path) -> dict:
    """Load parameter_groups.yaml → {param_name: group_id}."""
    if not path.exists():
        return {}
    with open(path) as f:
        data = yaml.safe_load(f)
    membership = {}
    for group in data.get("groups", []):
        gid = group.get("group_id", "unknown")
        for member in group.get("members", []):
            membership[member["name"]] = gid
    return membership


def load_prcc(path: Path) -> dict:
    """Load PRCC rankings → {param_name: {rank, mean_abs_prcc, significant}}."""
    if not path.exists():
        return {}
    rankings = {}
    with open(path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            name = row.get("parameter", "").strip()
            if not name:
                continue
            rankings[name] = {
                "rank": int(row.get("rank_prcc", 999)),
                "mean_abs_prcc": float(row.get("mean_abs_prcc", 0)),
                "significant": row.get("significant", "").lower() == "true",
            }
    return rankings


def load_cross_model(path: Path) -> dict:
    """Load cross_model_parameters.csv → {prior_name: {TNBC, CRC, ..., ref_name}}.

    Uses the ``alias`` column to map xlsx parameter names to pdac_priors.csv
    names.  When an alias is present the entry is keyed by the alias (i.e. the
    current prior name); the original xlsx name is stored as ``ref_name``.
    """
    if not path.exists():
        return {}
    models = ["TNBC", "CRC", "UM", "NSCLC", "HCC", "PDAC"]
    result = {}
    with open(path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            raw_name = row.get("name", "").strip()
            if not raw_name:
                continue
            alias = row.get("alias", "").strip()
            key = alias if alias else raw_name
            values = {"ref_name": raw_name}
            n_present = 0
            for m in models:
                v = row.get(m, "").strip()
                values[m] = v
                if v and v.upper() != "NA":
                    n_present += 1
            values["unit"] = row.get("unit", "")
            values["description"] = row.get("description", "")
            values["n_models"] = n_present
            result[key] = values
    return result


def _cross_model_summary(cross_entry: dict) -> str:
    """One-line summary of cross-model values for a parameter."""
    models = ["TNBC", "CRC", "UM", "NSCLC", "HCC"]
    vals = []
    for m in models:
        v = cross_entry.get(m, "")
        if v and v.upper() != "NA":
            # Truncate long annotations
            short = v.split("(")[0].strip()[:12]
            vals.append(f"{m}:{short}")
    if not vals:
        return ""
    return ", ".join(vals)


def load_submodel_priors(path: Path) -> dict | None:
    """Load submodel_priors.yaml → {param_name: {median, sigma, cv, source_targets}}."""
    if not path.exists():
        return None
    with open(path) as f:
        data = yaml.safe_load(f)
    if not data or "parameters" not in data:
        return None
    result = {"metadata": data.get("metadata", {}), "parameters": {}}
    for p in data["parameters"]:
        name = p["name"]
        marginal = p.get("marginal", {})
        result["parameters"][name] = {
            "distribution": marginal.get("distribution", "?"),
            "mu": marginal.get("mu"),
            "sigma": marginal.get("sigma"),
            "median": marginal.get("median"),
            "cv": marginal.get("cv"),
            "source_targets": p.get("source_targets", []),
        }
    return result


def load_compare_results(path: Path) -> dict | None:
    """Load compare_inference_results.yaml → structured comparison data."""
    if not path.exists():
        return None
    with open(path) as f:
        data = yaml.safe_load(f)
    if not data or "parameters" not in data:
        return None
    return data


def find_sbi_posteriors(sbi_dir: Path) -> list:
    """Find SBI posterior summary CSVs."""
    results = []
    for d in sorted(sbi_dir.glob("sbi_*")):
        summary = d / "posterior_summary.csv"
        samples = d / "posterior_samples.csv"
        if summary.exists() and samples.exists():
            results.append(
                {
                    "name": d.name,
                    "summary_path": summary,
                    "samples_path": samples,
                }
            )
    return results


def load_posterior_summary(path: Path) -> dict:
    """Load posterior_summary.csv → {param: {mean, std, median, ci_lo, ci_hi}}."""
    posteriors = {}
    with open(path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            name = row.get("", row.get("Unnamed: 0", "")).strip()
            if not name:
                continue
            try:
                posteriors[name] = {
                    "mean": float(row.get("mean", 0)),
                    "std": float(row.get("std", 0)),
                    "median": float(row.get("50%", 0)),
                    "ci_lo": float(row.get("2.5%", 0)),
                    "ci_hi": float(row.get("97.5%", 0)),
                }
            except (ValueError, TypeError):
                continue
    return posteriors


# ---------------------------------------------------------------------------
# MCMC sample loading and plotting
# ---------------------------------------------------------------------------


def load_joint_samples(cache_dir: Path) -> dict | None:
    """Load posterior samples from component cache files.

    Merges samples across all component_*.json files.
    Returns {param_name: list[float]} or None if no samples available.
    """
    if not cache_dir.exists():
        return None
    all_samples = {}
    # Load from component caches (current format)
    for path in sorted(cache_dir.glob("component_*.json")):
        try:
            with open(path) as f:
                data = json.load(f)
        except (json.JSONDecodeError, OSError):
            continue
        samples = data.get("samples", {})
        for pname, samps in samples.items():
            all_samples[pname] = samps
    # Also check legacy joint_*.json format
    for path in sorted(cache_dir.glob("joint_*.json")):
        try:
            with open(path) as f:
                data = json.load(f)
        except (json.JSONDecodeError, OSError):
            continue
        samples = data.get("joint_samples", {})
        for pname, samps in samples.items():
            if pname not in all_samples:
                all_samples[pname] = samps
    return all_samples if all_samples else None



def plot_marginals(
    priors: dict,
    compare_results: dict,
    joint_samples: dict | None,
    output_dir: Path,
) -> Path | None:
    """Plot prior vs posterior marginal densities for all constrained parameters.

    Returns path to saved figure, or None if no data.
    """
    import math

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    from scipy.stats import gaussian_kde, lognorm

    if not compare_results:
        return None

    params_data = compare_results.get("parameters", {})
    # Only plot parameters that have joint posterior results
    plot_params = sorted(
        name for name, pdata in params_data.items()
        if pdata.get("joint") and name in priors
    )
    if not plot_params:
        return None

    ncols = 6
    # Extra row at top for legend
    nrows = math.ceil(len(plot_params) / ncols) + 1
    fig, axes = plt.subplots(
        nrows, ncols, figsize=(3.2 * ncols, 2.5 * nrows),
        gridspec_kw={"height_ratios": [0.4] + [1] * (nrows - 1)},
    )
    axes = np.atleast_2d(axes)

    # Legend panel in top row
    from matplotlib.patches import Patch
    for c in range(ncols):
        axes[0, c].set_visible(False)
    legend_ax = fig.add_subplot(nrows, 1, 1)
    legend_ax.axis("off")
    legend_ax.legend(
        handles=[
            Patch(facecolor="#cc4444", alpha=0.25, label="Prior"),
            Patch(facecolor="#2266aa", alpha=0.25, label="Posterior (samples + KDE)"),
        ],
        fontsize=11, loc="center", ncol=2, frameon=True,
    )

    for idx, pname in enumerate(plot_params):
        row, col = divmod(idx, ncols)
        ax = axes[row + 1, col]  # +1 to skip legend row

        try:
            _plot_one_marginal(ax, pname, priors, params_data, joint_samples)
        except Exception:
            ax.clear()
            ax.text(0.5, 0.5, f"{pname}\n(plot failed)", ha="center", va="center",
                    fontsize=8, transform=ax.transAxes)
            ax.set_yticks([])
            ax.set_xticks([])
        ax.tick_params(axis="x", labelsize=7)

    # Hide unused axes (skip legend row)
    for idx in range(len(plot_params), (nrows - 1) * ncols):
        row, col = divmod(idx, ncols)
        axes[row + 1, col].set_visible(False)

    fig.suptitle("Prior vs Posterior Marginals", fontsize=12, y=1.01)
    try:
        fig.tight_layout()
    except Exception:
        pass  # tight_layout can fail with degenerate log-scale axes

    output_dir.mkdir(parents=True, exist_ok=True)
    out_path = output_dir / "prior_vs_posterior_marginals.png"
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    return out_path


def _plot_one_marginal(ax, pname, priors, params_data, joint_samples):
    """Plot a single prior vs posterior marginal."""
    import numpy as np
    from scipy.stats import gaussian_kde, lognorm

    prior_info = priors[pname]
    joint_info = params_data[pname]["joint"]

    prior_mu = prior_info["mu"]
    prior_sigma = prior_info["sigma"]
    post_sigma = joint_info.get("sigma") or prior_sigma
    post_median = joint_info.get("median")
    if post_median and post_median > 0:
        post_mu = np.log(post_median)
    else:
        post_mu = prior_mu

    # x-range: center on posterior, wide enough to show both
    center_mu = post_mu
    span_sigma = max(prior_sigma, post_sigma, 0.3)
    x_lo = max(np.exp(center_mu - 4.0 * span_sigma), 1e-30)
    x_hi = np.exp(center_mu + 4.0 * span_sigma)
    if x_hi <= x_lo:
        x_lo = np.exp(prior_mu - 3 * prior_sigma)
        x_hi = np.exp(prior_mu + 3 * prior_sigma)
    x = np.geomspace(x_lo, x_hi, 500)

    # Prior density (lognormal)
    prior_dist = lognorm(s=prior_sigma, scale=np.exp(prior_mu))
    ax.plot(x, prior_dist.pdf(x), color="#cc4444", lw=1.5, label="Prior")
    ax.fill_between(x, prior_dist.pdf(x), alpha=0.15, color="#cc4444")

    # Joint posterior: histogram + KDE from raw samples, or parametric fallback
    plotted_posterior = False
    if joint_samples and pname in joint_samples:
        samps = np.array(joint_samples[pname])
        samps = samps[np.isfinite(samps) & (samps > 0)]
        if len(samps) > 20:
            # Histogram (log-spaced bins)
            bins = np.geomspace(max(samps.min(), x_lo), min(samps.max(), x_hi), 40)
            ax.hist(samps, bins=bins, density=True, alpha=0.25, color="#2266aa",
                    edgecolor="none", label="Samples")
            plotted_posterior = True
        if len(samps) > 50:
            try:
                kde = gaussian_kde(np.log(samps))
                y_post = kde(np.log(x)) / x  # transform KDE from log-space
                ax.plot(x, y_post, color="#2266aa", lw=1.5, label="Posterior KDE")
                plotted_posterior = True
            except np.linalg.LinAlgError:
                pass

    if not plotted_posterior and joint_info.get("sigma") and joint_info.get("median"):
        ps = joint_info["sigma"]
        pm = np.log(joint_info["median"])
        if ps > 0 and np.isfinite(pm):
            post_dist = lognorm(s=ps, scale=np.exp(pm))
            ax.plot(x, post_dist.pdf(x), color="#2266aa", lw=1.5, label="Posterior", ls="--")
            ax.fill_between(x, post_dist.pdf(x), alpha=0.10, color="#2266aa")

    ax.set_title(pname, fontsize=12, fontweight="bold")
    ax.set_xscale("log")
    ax.set_xlim(x_lo, x_hi)
    ax.set_yticks([])


def _plot_sbc_ecdf(sbc_params: dict, output_dir: Path) -> Path | None:
    """Plot SBC rank ECDFs for NPE-inferred parameters."""
    import math

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    params_with_ranks = {
        k: v for k, v in sbc_params.items()
        if v.get("sbc", {}).get("ranks")
    }
    if not params_with_ranks:
        return None

    n_params = len(params_with_ranks)
    ncols = 4
    nrows = math.ceil(n_params / ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(3.5 * ncols, 2.5 * nrows))
    axes = np.atleast_2d(axes)

    for idx, (pname, pdata) in enumerate(sorted(params_with_ranks.items())):
        row, col = divmod(idx, ncols)
        ax = axes[row, col]

        sbc = pdata["sbc"]
        ranks = np.array(sbc["ranks"])
        n_sbc_posterior = int(sbc.get("expected_rank", 100) * 2)
        normalized = np.sort(ranks / n_sbc_posterior)

        # Difference ECDF: subtract uniform diagonal so perfect = flat at 0
        ecdf_y = np.arange(1, len(normalized) + 1) / len(normalized)
        diff = ecdf_y - normalized  # positive = biased low, negative = biased high
        ax.step(normalized, diff, color="#2266aa", lw=1.5, where="post")

        # Zero reference line
        ax.axhline(0, color="#999999", ls="--", lw=0.8)

        # 95% KS confidence band
        n = len(normalized)
        ks_crit = 1.36 / np.sqrt(n)
        ax.fill_between([0, 1], [-ks_crit, -ks_crit], [ks_crit, ks_crit],
                        alpha=0.1, color="#999999")

        issue = sbc.get("issue", "ok")
        ks_p = sbc.get("ks_p", 0)
        color = "#22aa44" if issue == "ok" else "#cc4444"
        ax.set_title(f"{pname}\n({issue}, p={ks_p:.3f})", fontsize=7, color=color)
        ax.set_xlim(0, 1)
        ax.set_ylim(-0.3, 0.3)
        ax.tick_params(labelsize=6)

    for idx in range(n_params, nrows * ncols):
        row, col = divmod(idx, ncols)
        axes[row, col].set_visible(False)

    fig.suptitle("SBC Rank ECDFs", fontsize=11, y=1.01)
    try:
        fig.tight_layout()
    except Exception:
        pass

    output_dir.mkdir(parents=True, exist_ok=True)
    out_path = output_dir / "sbc_rank_ecdf.png"
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    return out_path


def _plot_ppc_histograms(ppc_obs_list: list, output_dir: Path) -> Path | None:
    """Plot PPC: one panel per observable with prior, observed, posterior as histograms + KDEs."""
    import math

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    from scipy.stats import gaussian_kde, lognorm

    valid_obs = [o for o in ppc_obs_list if o.get("post_ci95")]
    if not valid_obs:
        return None

    n = len(valid_obs)
    ncols = 6
    # Extra row at top for legend
    nrows = math.ceil(n / ncols) + 1
    fig, axes = plt.subplots(
        nrows, ncols, figsize=(2.5 * ncols, 2.5 * nrows),
        gridspec_kw={"height_ratios": [0.4] + [1] * (nrows - 1)},
    )
    axes = np.atleast_2d(axes)

    # Legend panel in top row
    from matplotlib.patches import Patch
    for c in range(ncols):
        axes[0, c].set_visible(False)
    legend_ax = fig.add_subplot(nrows, 1, 1)
    legend_ax.axis("off")
    legend_ax.legend(
        handles=[
            Patch(facecolor="#cc4444", alpha=0.15, label="Prior pred."),
            Patch(facecolor="#22aa44", alpha=0.25, label="Observed"),
            Patch(facecolor="#2266aa", alpha=0.2, label="Posterior pred."),
        ],
        fontsize=11, loc="center", ncol=3, frameon=True,
    )

    def _hist_kde(ax, samples, color, alpha_hist, alpha_kde, label, lw=1.0):
        """Plot histogram + KDE from raw samples in log space."""
        samps = np.array(samples)
        samps = samps[np.isfinite(samps) & (samps > 0)]
        if len(samps) < 5:
            return
        lo, hi = samps.min() * 0.5, samps.max() * 2
        bins = np.geomspace(max(lo, 1e-30), hi, 30)
        ax.hist(samps, bins=bins, density=True, alpha=alpha_hist, color=color,
                edgecolor="none", label=label)
        if len(samps) >= 20:
            try:
                kde = gaussian_kde(np.log(samps))
                x = np.geomspace(max(lo, 1e-30), hi, 200)
                y = kde(np.log(x)) / x
                ax.plot(x, y, color=color, lw=lw, alpha=alpha_kde)
            except np.linalg.LinAlgError:
                pass

    def _ci_to_lognorm(med, ci):
        """Fit lognormal from median + CI95 (fallback when no samples)."""
        if med <= 0 or ci[1] <= 0:
            return None
        ci_lo = max(ci[0], med * 0.01)
        sigma = (np.log(ci[1]) - np.log(ci_lo)) / (2 * 1.96)
        if sigma <= 0.001:
            sigma = 0.01
        return lognorm(s=sigma, scale=med)

    for idx, obs in enumerate(valid_obs):
        row, col = divmod(idx, ncols)
        ax = axes[row + 1, col]  # +1 to skip legend row

        try:
            observed = obs["observed"]
            has_prior_samples = obs.get("prior_samples") and len(obs["prior_samples"]) >= 5
            has_post_samples = obs.get("post_samples") and len(obs["post_samples"]) >= 5
            has_obs_samples = obs.get("obs_samples") and len(obs["obs_samples"]) >= 5

            # Prior predictive (red) — histogram + KDE from samples, fallback to analytical
            if has_prior_samples:
                _hist_kde(ax, obs["prior_samples"], "#cc4444", 0.12, 0.7, "Prior pred.")
            elif obs.get("prior_ci95"):
                prior_med = obs.get("prior_median", (obs["prior_ci95"][0] + obs["prior_ci95"][1]) / 2)
                d = _ci_to_lognorm(prior_med, obs["prior_ci95"])
                if d:
                    all_bounds = [b for b in [*obs.get("prior_ci95", []), *obs.get("post_ci95", []), observed] if b and b > 0]
                    x = np.geomspace(min(all_bounds) * 0.3, max(all_bounds) * 3, 200)
                    ax.fill_between(x, d.pdf(x), alpha=0.12, color="#cc4444")
                    ax.plot(x, d.pdf(x), color="#cc4444", lw=0.8, alpha=0.7)

            # Observed bootstrap (green)
            if has_obs_samples:
                _hist_kde(ax, obs["obs_samples"], "#22aa44", 0.2, 0.9, "Observed")
            elif obs.get("obs_ci95"):
                d = _ci_to_lognorm(observed, obs["obs_ci95"])
                if d:
                    all_bounds = [b for b in [*obs.get("obs_ci95", []), *obs.get("post_ci95", []), observed] if b and b > 0]
                    x = np.geomspace(min(all_bounds) * 0.3, max(all_bounds) * 3, 200)
                    ax.fill_between(x, d.pdf(x), alpha=0.2, color="#22aa44")
                    ax.plot(x, d.pdf(x), color="#22aa44", lw=1.0)
            ax.axvline(observed, color="#22aa44", lw=0.8, ls="--", alpha=0.7)

            # Posterior predictive (blue)
            if has_post_samples:
                _hist_kde(ax, obs["post_samples"], "#2266aa", 0.18, 0.9, "Posterior pred.")
            else:
                post_ci = obs["post_ci95"]
                post_med = obs.get("post_median", (post_ci[0] + post_ci[1]) / 2)
                d = _ci_to_lognorm(post_med, post_ci)
                if d:
                    all_bounds = [b for b in [*post_ci, observed] if b and b > 0]
                    x = np.geomspace(min(all_bounds) * 0.3, max(all_bounds) * 3, 200)
                    ax.fill_between(x, d.pdf(x), alpha=0.18, color="#2266aa")
                    ax.plot(x, d.pdf(x), color="#2266aa", lw=1.0)

            ax.set_xscale("log")
            ax.set_yticks([])

            name = obs.get("name", "?")
            short = name.split("__")[-1] if "__" in name else name[-20:]
            covered = obs.get("covered", False)
            color = "#222222" if covered else "#cc4444"
            ax.set_title(short, fontsize=10, color=color, fontweight="bold")
            ax.tick_params(axis="x", labelsize=5)

        except Exception:
            ax.set_title("error", fontsize=10)

    # Hide unused (skip legend row)
    for idx in range(n, (nrows - 1) * ncols):
        row, col = divmod(idx, ncols)
        axes[row + 1, col].set_visible(False)

    total_cov = sum(1 for o in valid_obs if o.get("covered"))
    fig.suptitle(
        f"Posterior Predictive Check ({total_cov}/{n} covered)",
        fontsize=10, y=1.01,
    )
    try:
        fig.tight_layout()
    except Exception:
        pass

    output_dir.mkdir(parents=True, exist_ok=True)
    out_path = output_dir / "ppc_coverage.png"
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    return out_path


def plot_corner(
    priors: dict,
    compare_results: dict,
    joint_samples: dict | None,
    output_dir: Path,
    max_params: int = 12,
) -> Path | None:
    """Plot pairwise 2D posterior marginals for the most-constrained parameters.

    Returns path to saved figure, or None if insufficient data.
    """
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    from scipy.stats import gaussian_kde

    if not joint_samples or not compare_results:
        return None

    params_data = compare_results.get("parameters", {})
    # Pick parameters with highest contraction that have samples
    candidates = [
        (name, pdata["joint"]["contraction"])
        for name, pdata in params_data.items()
        if pdata.get("joint") and name in joint_samples and name in priors
    ]
    candidates.sort(key=lambda x: -x[1])
    corner_params = [name for name, _ in candidates[:max_params]]

    if len(corner_params) < 2:
        return None

    n = len(corner_params)
    fig, axes = plt.subplots(n, n, figsize=(2 * n, 2 * n))

    # Prepare sample arrays (log-space for better visualization)
    log_samples = {}
    for pname in corner_params:
        s = np.array(joint_samples[pname])
        s = s[np.isfinite(s) & (s > 0)]
        log_samples[pname] = np.log10(s)

    for i, pi in enumerate(corner_params):
        for j, pj in enumerate(corner_params):
            ax = axes[i, j]
            if j > i:
                ax.set_visible(False)
                continue

            si = log_samples[pi]
            sj = log_samples[pj]
            # Use min length
            n_samps = min(len(si), len(sj))
            si, sj = si[:n_samps], sj[:n_samps]

            if i == j:
                # Diagonal: 1D histogram
                ax.hist(si, bins=40, density=True, color="#2266aa", alpha=0.6,
                        edgecolor="none")
                # Prior density overlay
                mu = priors[pi]["mu"] / np.log(10)  # convert ln → log10
                sigma = priors[pi]["sigma"] / np.log(10)
                x = np.linspace(mu - 3.5 * sigma, mu + 3.5 * sigma, 200)
                from scipy.stats import norm
                ax.plot(x, norm.pdf(x, mu, sigma), color="#cc4444", lw=1.2)
            else:
                # Off-diagonal: 2D scatter + contour
                ax.scatter(sj, si, s=0.5, alpha=0.15, color="#2266aa",
                           rasterized=True)
                try:
                    xy = np.vstack([sj, si])
                    kde = gaussian_kde(xy)
                    xg = np.linspace(sj.min(), sj.max(), 50)
                    yg = np.linspace(si.min(), si.max(), 50)
                    X, Y = np.meshgrid(xg, yg)
                    Z = kde(np.vstack([X.ravel(), Y.ravel()])).reshape(X.shape)
                    ax.contour(X, Y, Z, levels=4, colors="#2266aa",
                               linewidths=0.6, alpha=0.7)
                except np.linalg.LinAlgError:
                    pass

            # Labels on edges only
            if i == n - 1:
                ax.set_xlabel(pj, fontsize=6, rotation=45, ha="right")
            else:
                ax.set_xticklabels([])
            if j == 0:
                ax.set_ylabel(pi, fontsize=6)
            else:
                ax.set_yticklabels([])
            ax.tick_params(labelsize=5)

    fig.suptitle(f"Joint Posterior Pairs (top {n} by contraction)", fontsize=11, y=1.01)
    fig.tight_layout()

    output_dir.mkdir(parents=True, exist_ok=True)
    out_path = output_dir / "joint_posterior_corner.png"
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    return out_path


# ---------------------------------------------------------------------------
# Priority scoring
# ---------------------------------------------------------------------------


def classify_param(name: str) -> str:
    """Classify parameter by type based on naming conventions."""
    if re.search(r"_50|EC50|ec50", name):
        return "EC50"
    if re.search(r"^k_.*sec$|^k_.*Sec$|^k_.*_sec_", name):
        return "secretion"
    if re.search(r"^k_.*deg$|^k_.*_deg$|^k_.*clear$", name):
        return "degradation"
    if re.search(r"^k_.*death$|^k_.*_death$", name):
        return "death"
    if re.search(r"^k_.*pro$|^k_.*prolif$|^k_.*_pro_", name):
        return "proliferation"
    if re.search(r"^k_.*rec$|^k_.*_rec$|^q_", name):
        return "trafficking"
    if re.search(r"^k_.*pol$|^k_.*_pol$", name):
        return "polarization"
    if re.search(r"^k_.*act$|^k_.*_act$|^k_.*activation", name):
        return "activation"
    if re.search(r"^k_.*kill$|^k_.*phago$", name):
        return "killing"
    if re.search(r"^k_.*exh", name):
        return "exhaustion"
    if re.search(r"^f_|^rho_|^r_", name):
        return "fraction"
    if re.search(r"^n_|^N_|^N_div_base$", name):
        return "count"
    if re.search(r"^d_|^phi_|^E_", name):
        return "biophysical"
    return "rate"


def _fmt_sigma(val) -> str:
    """Format sigma values consistently."""
    if val is None:
        return "---"
    return f"{float(val):.2f}"


def _contraction_bar(contraction: float) -> str:
    """Visual contraction indicator."""
    if contraction >= 0.5:
        return f"**{contraction:.0%}**"
    if contraction >= 0.2:
        return f"{contraction:.0%}"
    if contraction >= 0:
        return f"~{contraction:.0%}~"
    return f"_{contraction:.0%}_"


def compute_priority(
    sigma: float,
    prcc_rank: int | None,
    n_targets: int,
    in_group: bool,
) -> float:
    """Higher score = higher priority for extraction.

    Factors:
    - High sigma (unconstrained) → high priority
    - Low PRCC rank (high sensitivity) → high priority
    - No existing targets → high priority
    - Not in a parameter group (no partial pooling fallback) → higher priority
    """
    # Sigma contribution (0-1, normalized to typical range 0.3-1.5)
    sigma_score = min(sigma / 1.0, 1.5)

    # PRCC contribution (0-1, rank 1 = highest)
    if prcc_rank is not None:
        prcc_score = max(0, 1.0 - (prcc_rank - 1) / 194)
    else:
        prcc_score = 0.3  # unknown sensitivity → moderate

    # Target coverage penalty
    coverage_penalty = 1.0 / (1 + n_targets)

    # Group membership discount (grouped params get partial pooling)
    group_factor = 0.7 if in_group else 1.0

    return sigma_score * prcc_score * coverage_penalty * group_factor


# ---------------------------------------------------------------------------
# Report generation
# ---------------------------------------------------------------------------


def generate_report(
    priors: dict,
    targets: dict,
    groups: dict,
    prcc: dict,
    submodel_posteriors: dict | None,
    compare_results: dict | None,
    sbi_runs: list,
    joint_samples: dict | None = None,
    output_dir: Path | None = None,
    cross_model: dict | None = None,
) -> str:
    import math

    lines = []
    n_total = len(priors)
    n_covered = sum(1 for p in priors if p in targets)
    n_grouped = sum(1 for p in priors if p in groups)
    has_prcc = bool(prcc)

    # Compute scored list for ALL params (covered and uncovered)
    scored = []
    for name, info in priors.items():
        prcc_info = prcc.get(name, {})
        prcc_rank = prcc_info.get("rank") if prcc_info else None
        n_tgt = len(targets.get(name, []))

        # Use posterior sigma if available, otherwise prior
        sigma_val = info["sigma"]
        sigma_src = "prior"
        if compare_results and name in compare_results.get("parameters", {}):
            joint = compare_results["parameters"][name].get("joint") or {}
            if joint.get("sigma") is not None:
                sigma_val = float(joint["sigma"])
                sigma_src = "npe"
        elif submodel_posteriors and name in submodel_posteriors.get("parameters", {}):
            sp_sigma = submodel_posteriors["parameters"][name].get("sigma")
            if sp_sigma is not None:
                sigma_val = float(sp_sigma)
                sigma_src = "post"

        xmodel = (cross_model or {}).get(name)
        scored.append({
            "name": name,
            "score": compute_priority(sigma_val, prcc_rank, n_tgt, name in groups),
            "sigma": sigma_val,
            "sigma_src": sigma_src,
            "units": info["units"],
            "prcc_rank": prcc_rank,
            "prcc_significant": prcc_info.get("significant", False),
            "group": groups.get(name),
            "type": classify_param(name),
            "n_targets": n_tgt,
            "cross_model": _cross_model_summary(xmodel) if xmodel else "",
            "cross_n_models": xmodel["n_models"] if xmodel else 0,
        })
    scored.sort(key=lambda x: x["score"], reverse=True)

    # ================================================================
    # HEADER
    # ================================================================
    lines.append("# Parameter Coverage Audit\n")
    pct = 100 * n_covered / n_total
    filled = round(pct / 5)
    bar = "=" * filled + "-" * (20 - filled)
    lines.append(f"**[{bar}] {n_covered}/{n_total} parameters covered ({pct:.0f}%)**\n")

    if not has_prcc:
        lines.append("> PRCC rankings are stale or missing. Run `python workflows/prcc_sensitivity.py` to update.\n")

    # ================================================================
    # 1. WHAT SHOULD I EXTRACT NEXT?
    # ================================================================
    lines.append("---\n")
    lines.append("## What should I extract next?\n")

    if scored:
        lines.append("Ranked by impact (PRCC sensitivity x uncertainty). Covered params with weak contraction also appear.\n")
        has_xmodel = cross_model and any(s["cross_n_models"] > 0 for s in scored[:20])
        hdr = "| # | Parameter | Type | Sigma | PRCC | Targets | Score |"
        sep = "|--:|-----------|------|------:|-----:|:-------:|------:|"
        if has_xmodel:
            hdr += " Models |"
            sep += "-------:|"
        lines.append(hdr)
        lines.append(sep)
        for i, s in enumerate(scored[:20], 1):
            rank = f"#{s['prcc_rank']}" if s["prcc_rank"] is not None else ""
            sigma_str = f"{s['sigma']:.2f}"
            if s["sigma_src"] != "prior":
                sigma_str += f" ({s['sigma_src']})"
            tgt_str = str(s["n_targets"]) if s["n_targets"] > 0 else "---"
            row = (
                f"| {i} | `{s['name']}` | {s['type']} | "
                f"{sigma_str} | {rank} | {tgt_str} | {s['score']:.2f} |"
            )
            if has_xmodel:
                row += f" {s['cross_n_models']}/6 |" if s["cross_n_models"] else " --- |"
            lines.append(row)
        if len(scored) > 20:
            tail = f"| | *...{len(scored) - 20} more* | | | | | |"
            if has_xmodel:
                tail += " |"
            lines.append(tail)
        lines.append("")

    # Easy extraction candidates (uncovered or poorly constrained)
    easy = [s for s in scored if s["type"] in ("EC50", "secretion") and s["sigma"] > 0.4]
    if easy:
        lines.append("### Low-hanging fruit\n")
        lines.append("EC50s → `direct_fit` (Hill curve from dose-response). Secretion rates → `batch_accumulation` (ELISA).\n")
        lines.append("| Parameter | Type | Sigma | PRCC | Units |")
        lines.append("|-----------|------|------:|-----:|-------|")
        for s in sorted(easy, key=lambda x: x["score"], reverse=True)[:15]:
            rank = f"#{s['prcc_rank']}" if s["prcc_rank"] is not None else ""
            lines.append(f"| `{s['name']}` | {s['type']} | {s['sigma']:.2f} | {rank} | {s['units']} |")
        lines.append("")

    # Parameter group gaps
    if groups:
        group_members = defaultdict(list)
        for name, gid in groups.items():
            group_members[gid].append((name, name in targets))
        incomplete = {
            gid: members for gid, members in group_members.items()
            if any(not c for _, c in members)
        }
        if incomplete:
            lines.append("### Parameter group gaps\n")
            lines.append("Extracting one member constrains the whole group via partial pooling.\n")
            lines.append("| Group | Coverage | Still needed |")
            lines.append("|-------|:--------:|-------------|")
            for gid, members in sorted(incomplete.items()):
                n_cov = sum(1 for _, c in members if c)
                needed = ", ".join(f"`{n}`" for n, c in members if not c)
                lines.append(f"| {gid} | {n_cov}/{len(members)} | {needed} |")
            lines.append("")

    # Unconstrained by type (one-liner)
    type_counts = defaultdict(int)
    for s in scored:
        type_counts[s["type"]] += 1
    type_summary = " | ".join(f"**{t}** {c}" for t, c in sorted(type_counts.items(), key=lambda x: -x[1]))
    lines.append(f"*Remaining by type: {type_summary}*\n")

    # ================================================================
    # 2. ARE MY EXISTING TARGETS WORKING?
    # ================================================================
    lines.append("---\n")
    lines.append("## Are my existing targets working?\n")

    # Problems first
    has_problems = False

    # Tension from compare_inference
    if compare_results:
        cr_params = compare_results["parameters"]
        tension_params = {k: v for k, v in cr_params.items() if v.get("tension")}
        if tension_params:
            has_problems = True
            lines.append("### Conflicting targets\n")
            lines.append("These parameters get >3x different estimates from different targets. The targets may have incompatible data, missing Hill functions, or unit errors.\n")
            for pname, pdata in sorted(tension_params.items()):
                singles = pdata.get("single_targets", [])
                medians = [s["median"] for s in singles]
                ratio = max(medians) / min(medians) if min(medians) > 0 else float("inf")
                lines.append(f"**`{pname}`** ({ratio:.1f}x spread)\n")
                lines.append("| Target | Median | Contraction |")
                lines.append("|--------|-------:|:-----------:|")
                for s in singles:
                    lines.append(f"| {s['target_id']} | {s['median']:.4g} | {s['contraction']:.0%} |")
                lines.append("")

    # Weak contraction
    weak_params = []
    if compare_results:
        weak_params = [
            (k, v) for k, v in compare_results["parameters"].items()
            if v.get("flags") and "weak_contraction" in v["flags"]
        ]
    elif submodel_posteriors:
        sp = submodel_posteriors["parameters"]
        weak_params = [
            (name, {"joint": {"contraction": 1.0 - info["sigma"] / priors.get(name, {}).get("sigma", 1)}})
            for name, info in sp.items()
            if info.get("sigma") and priors.get(name, {}).get("sigma")
            and info["sigma"] / priors[name]["sigma"] > 0.8
        ]
    if weak_params:
        has_problems = True
        lines.append("### Weak targets\n")
        lines.append("These have submodel targets but the data barely moved the prior. The target may be uninformative, or the translation sigma is too large.\n")
        lines.append("| Parameter | Contraction | Targets |")
        lines.append("|-----------|:-----------:|---------|")
        for pname, pdata in sorted(weak_params, key=lambda x: x[1].get("joint", {}).get("contraction", 0)):
            contr = pdata.get("joint", {}).get("contraction", 0)
            tgt_list = ", ".join(targets.get(pname, []))
            lines.append(f"| `{pname}` | {contr:.0%} | {tgt_list} |")
        lines.append("")

    # MCMC warnings
    if compare_results:
        diag_warnings = [
            (pname, pdata.get("mcmc_diagnostics", {}))
            for pname, pdata in compare_results["parameters"].items()
            if pdata.get("mcmc_diagnostics", {}).get("n_eff", 999) < 100
            or pdata.get("mcmc_diagnostics", {}).get("r_hat", 1.0) > 1.05
        ]
        if diag_warnings:
            has_problems = True
            lines.append("### MCMC issues\n")
            for pname, diag in diag_warnings:
                lines.append(f"- `{pname}`: n_eff={diag.get('n_eff', '?')}, r_hat={diag.get('r_hat', '?')}")
            lines.append("")

        n_div = compare_results["metadata"].get("num_divergences", 0)
        if n_div > 0:
            lines.append(f"> Joint MCMC had **{n_div} divergences** — may indicate prior-model conflict.\n")

    # SBC diagnostics (NPE components)
    if compare_results:
        sbc_params = {
            k: v for k, v in compare_results.get("parameters", {}).items()
            if v.get("sbc")
        }
        if sbc_params:
            sbc_fail = {k: v for k, v in sbc_params.items() if not v["sbc"]["calibrated"]}
            sbc_pass = {k: v for k, v in sbc_params.items() if v["sbc"]["calibrated"]}
            n_sbc = len(sbc_params)
            lines.append(f"### SBC calibration (NPE components)\n")
            lines.append(
                f"{len(sbc_pass)}/{n_sbc} params well-calibrated (KS p > 0.01)\n"
            )
            import math
            lines.append("| Parameter | KS p | Bias | Dispersion | Interpretation |")
            lines.append("|-----------|:----:|:----:|:----------:|----------------|")
            for pname in sorted(sbc_params):
                sbc = sbc_params[pname]["sbc"]
                ranks = sbc.get("ranks", [])
                expected = sbc.get("expected_rank", 100)
                mean_rank = sbc.get("mean_rank", expected)
                ks_p = sbc.get("ks_p", 1.0)

                # Bias: (mean - expected) / expected as percentage
                bias_pct = (mean_rank - expected) / expected * 100

                # Dispersion: std(ranks) / std(uniform)
                # Uniform on [0, N] has std = N / sqrt(12)
                n_post = int(expected * 2)
                uniform_std = n_post / math.sqrt(12)
                if ranks:
                    import numpy as _np
                    rank_std = float(_np.std(ranks))
                    dispersion = rank_std / uniform_std
                else:
                    dispersion = 1.0

                # Interpretation
                parts = []
                if abs(bias_pct) > 5:
                    parts.append("biased " + ("low" if bias_pct > 0 else "high"))
                if dispersion > 1.15:
                    parts.append("overconfident")
                elif dispersion < 0.85:
                    parts.append("underconfident")
                if not parts:
                    interp = "OK" if ks_p > 0.01 else "marginal"
                else:
                    interp = ", ".join(parts)

                bias_str = f"{bias_pct:+.1f}%"
                disp_str = f"{dispersion:.2f}"
                lines.append(
                    f"| `{pname}` | {ks_p:.4f} | {bias_str} | {disp_str} | {interp} |"
                )
            lines.append("")
            lines.append(
                "> **Bias**: (mean_rank - expected) / expected. "
                "Positive = posterior biased low. "
                "**Dispersion**: std(ranks) / std(uniform). "
                ">1 = overconfident (too narrow), <1 = underconfident (too wide).\n"
            )
            if sbc_fail:
                has_problems = True

    # PPC
    if compare_results:
        ppc_obs_list = compare_results.get("ppc_observables", [])
        meta = compare_results.get("metadata", {})
        ppc_n = meta.get("ppc_n_total", 0)
        ppc_cov = meta.get("ppc_n_covered", 0)
        if ppc_n > 0:
            lines.append(f"### Posterior predictive coverage\n")
            lines.append(f"**{ppc_cov}/{ppc_n}** observables covered by 95% CI ({100*ppc_cov/ppc_n:.0f}%)\n")

            # PPC histogram plot
            if output_dir and ppc_obs_list:
                fig_dir = output_dir / "parameter_audit_report_files"
                ppc_plot = _plot_ppc_histograms(ppc_obs_list, fig_dir)
                if ppc_plot:
                    rel = ppc_plot.relative_to(output_dir)
                    lines.append(f"![PPC Histograms]({rel})\n")

    if not has_problems:
        lines.append("No issues detected. All targets are constraining their parameters.\n")

    # Working well — contraction summary
    if submodel_posteriors or compare_results:
        lines.append("### Contraction summary\n")
        all_constrained = []
        source = compare_results["parameters"] if compare_results else submodel_posteriors["parameters"]
        for name in sorted(source.keys()):
            pdata = source[name]
            prior_sigma = priors.get(name, {}).get("sigma")
            if compare_results:
                joint = pdata.get("joint") or {}
                post_sigma = joint.get("sigma")
                contr = joint.get("contraction")
                median = joint.get("median")
            else:
                post_sigma = pdata.get("sigma")
                median = pdata.get("median")
                contr = (1.0 - post_sigma / prior_sigma) if prior_sigma and post_sigma else None
            if contr is None:
                continue
            all_constrained.append((name, prior_sigma, post_sigma, median, contr))

        all_constrained.sort(key=lambda x: -x[4])
        lines.append("| Parameter | Prior Sigma | Post Sigma | Median | Contraction | n_eff | r_hat |")
        lines.append("|-----------|:----------:|:---------:|-------:|:-----------:|------:|------:|")
        for name, ps, post_s, med, contr in all_constrained:
            ps_str = _fmt_sigma(ps)
            post_str = _fmt_sigma(post_s)
            med_str = f"{med:.4g}" if med is not None else "---"
            # Get MCMC diagnostics
            pdata = source.get(name, {})
            mcmc = pdata.get("mcmc_diagnostics", {})
            neff = f"{mcmc['n_eff']:.0f}" if mcmc.get("n_eff") else "---"
            rhat = f"{mcmc['r_hat']:.3f}" if mcmc.get("r_hat") and mcmc["r_hat"] != 1.0 else "---"
            lines.append(f"| `{name}` | {ps_str} | {post_str} | {med_str} | {_contraction_bar(contr)} | {neff} | {rhat} |")
        lines.append("")

    # Prior vs posterior distribution plots
    if output_dir and compare_results:
        fig_dir = output_dir / "parameter_audit_report_files"

        marginals_path = plot_marginals(
            priors, compare_results, joint_samples, fig_dir,
        )
        if marginals_path:
            rel = marginals_path.relative_to(output_dir)
            lines.append("### Prior vs posterior marginals\n")
            lines.append(f"![Prior vs posterior marginals]({rel})\n")

        # Corner plot disabled for now
        # corner_path = plot_corner(priors, compare_results, joint_samples, fig_dir)
        # if corner_path:
        #     rel = corner_path.relative_to(output_dir)
        #     lines.append("### Joint posterior pairs\n")
        #     lines.append(f"![Joint posterior corner plot]({rel})\n")

    # ================================================================
    # 3. WHAT'S LEFT BEFORE STAGE 2?
    # ================================================================
    lines.append("---\n")
    lines.append("## What's left before stage 2?\n")

    # Coverage summary
    lines.append(f"**{n_covered}/{n_total}** parameters have submodel targets ({pct:.0f}%).\n")

    # How many of the PRCC-significant params are covered?
    if has_prcc:
        sig_params = [k for k, v in prcc.items() if v.get("significant")]
        sig_covered = sum(1 for p in sig_params if p in targets)
        lines.append(
            f"Of **{len(sig_params)} PRCC-significant** parameters, "
            f"**{sig_covered}** have targets ({100*sig_covered/max(len(sig_params),1):.0f}%).\n"
        )

    # Covered parameters list (compact)
    lines.append(f"### Covered ({n_covered})\n")
    lines.append("| Parameter | Type | Targets | Group | PRCC |")
    lines.append("|-----------|------|:-------:|-------|-----:|")
    for name in sorted(targets.keys()):
        if name not in priors:
            continue
        ptype = classify_param(name)
        n_t = len(targets[name])
        group = groups.get(name, "")
        rank = prcc.get(name, {}).get("rank")
        rank_str = f"#{rank}" if rank else ""
        lines.append(f"| `{name}` | {ptype} | {n_t} | {group} | {rank_str} |")
    lines.append("")

    # SBI runs (if any)
    if sbi_runs:
        lines.append("### Stage 2 runs available\n")
        for run in sbi_runs:
            posteriors = load_posterior_summary(run["summary_path"])
            n_post = len(posteriors) if posteriors else 0
            lines.append(f"- **{run['name']}** — {n_post} parameters")
        lines.append("")

    # ================================================================
    # APPENDIX: Cross-model parameter comparison
    # ================================================================
    if cross_model:
        # Find params in our priors that have cross-model data
        matched = [(name, cross_model[name]) for name in sorted(priors) if name in cross_model]
        if matched:
            lines.append("---\n")
            lines.append("## Appendix: Cross-model parameter comparison\n")
            lines.append(
                "Values used for the same parameter across QSPIO cancer models "
                "(TNBC, CRC, UM, NSCLC, HCC, PDAC). "
                "Parameters where our PDAC value differs substantially from other models "
                "may warrant validation.\n"
            )
            lines.append(
                "| Parameter | Ref name | TNBC | CRC | UM | NSCLC | HCC | PDAC (ref) | PDAC (current) | Unit |"
            )
            lines.append(
                "|-----------|----------|------|-----|-----|-------|-----|------------|:--------------:|------|"
            )
            for name, xm in matched:
                ref_name = xm.get("ref_name", name)
                alias_col = f"`{ref_name}`" if ref_name != name else ""
                cols = [xm.get(m, "") or "---" for m in ["TNBC", "CRC", "UM", "NSCLC", "HCC"]]
                # Truncate long value strings for readability
                cols = [c[:18] if len(c) > 18 else c for c in cols]
                pdac_ref = xm.get("PDAC", "") or "---"
                if len(pdac_ref) > 18:
                    pdac_ref = pdac_ref[:18]
                # Use posterior median if submodel target exists, else prior
                has_target = name in targets
                post_median = None
                if has_target and compare_results and name in compare_results.get("parameters", {}):
                    joint = compare_results["parameters"][name].get("joint") or {}
                    post_median = joint.get("median")
                elif has_target and submodel_posteriors and name in submodel_posteriors.get("parameters", {}):
                    post_median = submodel_posteriors["parameters"][name].get("median")
                if post_median is not None:
                    current_str = f"**{post_median:.4g}**"
                else:
                    current_str = f"{priors[name]['median']:.4g}"
                unit = xm.get("unit", "")
                lines.append(
                    f"| `{name}` | {alias_col} | {cols[0]} | {cols[1]} | {cols[2]} | "
                    f"{cols[3]} | {cols[4]} | {pdac_ref} | {current_str} | {unit} |"
                )
            lines.append("")
            lines.append(
                "> **Bold** PDAC (current) values are posterior medians from submodel inference; "
                "plain values are prior medians.\n"
            )

        # Fixed parameters: in cross-model CSV but not in priors
        fixed = [(name, cross_model[name]) for name in sorted(cross_model) if name not in priors]
        if fixed:
            lines.append("### Fixed / derived parameters\n")
            lines.append(
                "Cancer-type-specific parameters not varied in SBI "
                "(constants, PK params, or derived quantities).\n"
            )
            lines.append(
                "| Parameter | TNBC | CRC | UM | NSCLC | HCC | PDAC (ref) | Unit |"
            )
            lines.append(
                "|-----------|------|-----|-----|-------|-----|------------|------|"
            )
            for name, xm in fixed:
                cols = [xm.get(m, "") or "---" for m in ["TNBC", "CRC", "UM", "NSCLC", "HCC"]]
                cols = [c[:18] if len(c) > 18 else c for c in cols]
                pdac_ref = xm.get("PDAC", "") or "---"
                if len(pdac_ref) > 18:
                    pdac_ref = pdac_ref[:18]
                unit = xm.get("unit", "")
                lines.append(
                    f"| `{name}` | {cols[0]} | {cols[1]} | {cols[2]} | "
                    f"{cols[3]} | {cols[4]} | {pdac_ref} | {unit} |"
                )
            lines.append("")

    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def main():
    parser = argparse.ArgumentParser(description="Parameter coverage audit")
    parser.add_argument(
        "--output",
        type=Path,
        default=None,
        help="Output markdown file (default: print to stdout)",
    )
    args = parser.parse_args()

    priors = load_priors(PRIORS_CSV)
    targets = load_submodel_targets(SUBMODEL_DIR)
    groups = load_parameter_groups(PARAM_GROUPS)
    prcc = load_prcc(PRCC_CSV)
    cross_model = load_cross_model(CROSS_MODEL_CSV)
    submodel_posteriors = load_submodel_priors(SUBMODEL_PRIORS)
    compare_results = load_compare_results(COMPARE_RESULTS)
    sbi_runs = find_sbi_posteriors(SBI_DIR)

    # Load NPE samples from compare_inference cache (if available)
    joint_samples = load_joint_samples(COMPARE_CACHE)
    if joint_samples:
        print(f"Loaded joint samples for {len(joint_samples)} parameters")

    output_dir = args.output.parent if args.output else None

    report = generate_report(
        priors, targets, groups, prcc, submodel_posteriors, compare_results, sbi_runs,
        joint_samples=joint_samples,
        output_dir=output_dir,
        cross_model=cross_model,
    )

    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(report)
        print(f"Report written to {args.output}")
    else:
        print(report)


if __name__ == "__main__":
    main()
