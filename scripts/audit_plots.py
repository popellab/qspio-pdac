"""Plotting functions for the parameter coverage audit report.

Extracted from parameter_audit.py to keep the report generator focused on
data loading and markdown generation.
"""

from __future__ import annotations

import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch
from scipy.stats import gaussian_kde, lognorm


# ---------------------------------------------------------------------------
# Shared grid scaffold
# ---------------------------------------------------------------------------


def _make_grid(
    n_panels: int,
    ncols: int = 6,
    *,
    legend_handles: list[Patch] | None = None,
    cell_size: tuple[float, float] = (3.2, 2.5),
):
    """Create a figure with a grid of axes plus an optional top-row legend.

    Returns (fig, panel_axes) where panel_axes is a flat list of length
    n_panels (legend row excluded).
    """
    has_legend = legend_handles is not None
    nrows = math.ceil(n_panels / ncols) + (1 if has_legend else 0)
    height_ratios = ([0.4] if has_legend else []) + [1] * (nrows - (1 if has_legend else 0))

    fig, axes = plt.subplots(
        nrows, ncols,
        figsize=(cell_size[0] * ncols, cell_size[1] * nrows),
        gridspec_kw={"height_ratios": height_ratios},
    )
    axes = np.atleast_2d(axes)

    if has_legend:
        for c in range(ncols):
            axes[0, c].set_visible(False)
        legend_ax = fig.add_subplot(nrows, 1, 1)
        legend_ax.axis("off")
        legend_ax.legend(
            handles=legend_handles,
            fontsize=11, loc="center", ncol=len(legend_handles), frameon=True,
        )

    data_row_offset = 1 if has_legend else 0
    panel_axes = []
    for idx in range(n_panels):
        row, col = divmod(idx, ncols)
        panel_axes.append(axes[row + data_row_offset, col])

    # Hide unused cells
    total_cells = (nrows - data_row_offset) * ncols
    for idx in range(n_panels, total_cells):
        row, col = divmod(idx, ncols)
        axes[row + data_row_offset, col].set_visible(False)

    return fig, panel_axes


def _save(fig, output_dir: Path, filename: str, title: str) -> Path:
    """Save figure with standard settings."""
    fig.suptitle(title, fontsize=12, y=1.01)
    try:
        fig.tight_layout()
    except Exception:
        pass
    output_dir.mkdir(parents=True, exist_ok=True)
    out_path = output_dir / filename
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    return out_path


# ---------------------------------------------------------------------------
# Log-space KDE helpers
# ---------------------------------------------------------------------------


def _log_hist_kde(ax, samples, color, alpha_hist, alpha_kde, label, lw=1.0):
    """Plot histogram + KDE from positive samples in log space."""
    samps = np.asarray(samples)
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


# ---------------------------------------------------------------------------
# Prior vs posterior marginals
# ---------------------------------------------------------------------------


def plot_marginals(
    priors: dict,
    compare_results: dict,
    joint_samples: dict | None,
    output_dir: Path,
) -> Path | None:
    """Plot prior vs posterior marginal densities for all constrained parameters."""
    params_data = compare_results.get("parameters", {})
    plot_params = sorted(
        name for name, pdata in params_data.items()
        if pdata.get("joint") and name in priors
    )
    if not plot_params:
        return None

    fig, panel_axes = _make_grid(
        len(plot_params),
        legend_handles=[
            Patch(facecolor="#cc4444", alpha=0.25, label="Prior"),
            Patch(facecolor="#2266aa", alpha=0.25, label="Posterior (samples + KDE)"),
        ],
    )

    for ax, pname in zip(panel_axes, plot_params):
        try:
            _plot_one_marginal(ax, pname, priors, params_data, joint_samples)
        except Exception:
            ax.clear()
            ax.text(0.5, 0.5, f"{pname}\n(plot failed)", ha="center", va="center",
                    fontsize=8, transform=ax.transAxes)
            ax.set_yticks([])
            ax.set_xticks([])
        ax.tick_params(axis="x", labelsize=7)

    return _save(fig, output_dir, "prior_vs_posterior_marginals.png",
                 "Prior vs Posterior Marginals")


def _plot_one_marginal(ax, pname, priors, params_data, joint_samples):
    """Plot a single prior vs posterior marginal."""
    prior_info = priors[pname]
    joint_info = params_data[pname]["joint"]

    prior_mu = prior_info["mu"]
    prior_sigma = prior_info["sigma"]
    post_sigma = joint_info.get("sigma") or prior_sigma
    post_median = joint_info.get("median")
    post_mu = np.log(post_median) if (post_median and post_median > 0) else prior_mu

    # x-range: center on posterior, wide enough to show both
    span_sigma = max(prior_sigma, post_sigma, 0.3)
    x_lo = max(np.exp(post_mu - 4.0 * span_sigma), 1e-30)
    x_hi = np.exp(post_mu + 4.0 * span_sigma)
    if x_hi <= x_lo:
        x_lo = np.exp(prior_mu - 3 * prior_sigma)
        x_hi = np.exp(prior_mu + 3 * prior_sigma)
    x = np.geomspace(x_lo, x_hi, 500)

    # Prior density
    prior_dist = lognorm(s=prior_sigma, scale=np.exp(prior_mu))
    ax.plot(x, prior_dist.pdf(x), color="#cc4444", lw=1.5)
    ax.fill_between(x, prior_dist.pdf(x), alpha=0.15, color="#cc4444")

    # Posterior: histogram + KDE from raw samples, or parametric fallback
    plotted = False
    if joint_samples and pname in joint_samples:
        samps = np.asarray(joint_samples[pname])
        samps = samps[np.isfinite(samps) & (samps > 0)]
        if len(samps) > 20:
            bins = np.geomspace(max(samps.min(), x_lo), min(samps.max(), x_hi), 40)
            ax.hist(samps, bins=bins, density=True, alpha=0.25, color="#2266aa",
                    edgecolor="none")
            plotted = True
        if len(samps) > 50:
            try:
                kde = gaussian_kde(np.log(samps))
                ax.plot(x, kde(np.log(x)) / x, color="#2266aa", lw=1.5)
                plotted = True
            except np.linalg.LinAlgError:
                pass

    if not plotted and joint_info.get("sigma") and joint_info.get("median"):
        ps = joint_info["sigma"]
        pm = np.log(joint_info["median"])
        if ps > 0 and np.isfinite(pm):
            post_dist = lognorm(s=ps, scale=np.exp(pm))
            ax.plot(x, post_dist.pdf(x), color="#2266aa", lw=1.5, ls="--")
            ax.fill_between(x, post_dist.pdf(x), alpha=0.10, color="#2266aa")

    ax.set_title(pname, fontsize=12, fontweight="bold")
    ax.set_xscale("log")
    ax.set_xlim(x_lo, x_hi)
    ax.set_yticks([])


# ---------------------------------------------------------------------------
# Posterior predictive check histograms
# ---------------------------------------------------------------------------


def plot_ppc_histograms(ppc_obs_list: list, output_dir: Path) -> Path | None:
    """Plot PPC: one panel per observable with prior, observed, posterior."""
    valid_obs = [o for o in ppc_obs_list if o.get("post_ci95")]
    if not valid_obs:
        return None

    fig, panel_axes = _make_grid(
        len(valid_obs),
        cell_size=(2.5, 2.5),
        legend_handles=[
            Patch(facecolor="#cc4444", alpha=0.15, label="Prior pred."),
            Patch(facecolor="#22aa44", alpha=0.25, label="Observed"),
            Patch(facecolor="#2266aa", alpha=0.2, label="Posterior pred."),
        ],
    )

    for ax, obs in zip(panel_axes, valid_obs):
        try:
            _plot_one_ppc(ax, obs)
        except Exception:
            ax.set_title("error", fontsize=10)

    total_cov = sum(1 for o in valid_obs if o.get("covered"))
    n = len(valid_obs)
    return _save(fig, output_dir, "ppc_coverage.png",
                 f"Posterior Predictive Check ({total_cov}/{n} covered)")


def _plot_one_ppc(ax, obs):
    """Plot a single PPC panel."""
    observed = obs["observed"]
    has_prior_samples = obs.get("prior_samples") and len(obs["prior_samples"]) >= 5
    has_post_samples = obs.get("post_samples") and len(obs["post_samples"]) >= 5
    has_obs_samples = obs.get("obs_samples") and len(obs["obs_samples"]) >= 5

    # Prior predictive (red)
    if has_prior_samples:
        _log_hist_kde(ax, obs["prior_samples"], "#cc4444", 0.12, 0.7, "Prior pred.")
    elif obs.get("prior_ci95"):
        prior_med = obs.get("prior_median", (obs["prior_ci95"][0] + obs["prior_ci95"][1]) / 2)
        _plot_lognorm_fill(ax, prior_med, obs["prior_ci95"], obs, "#cc4444", 0.12, 0.7)

    # Observed (green)
    if has_obs_samples:
        _log_hist_kde(ax, obs["obs_samples"], "#22aa44", 0.2, 0.9, "Observed")
    elif obs.get("obs_ci95"):
        _plot_lognorm_fill(ax, observed, obs["obs_ci95"], obs, "#22aa44", 0.2, 1.0)
    ax.axvline(observed, color="#22aa44", lw=0.8, ls="--", alpha=0.7)

    # Posterior predictive (blue)
    if has_post_samples:
        _log_hist_kde(ax, obs["post_samples"], "#2266aa", 0.18, 0.9, "Posterior pred.")
    else:
        post_ci = obs["post_ci95"]
        post_med = obs.get("post_median", (post_ci[0] + post_ci[1]) / 2)
        _plot_lognorm_fill(ax, post_med, post_ci, obs, "#2266aa", 0.18, 1.0)

    ax.set_xscale("log")
    ax.set_yticks([])

    name = obs.get("name", "?")
    short = name.split("__")[-1] if "__" in name else name[-20:]
    covered = obs.get("covered", False)
    color = "#222222" if covered else "#cc4444"
    ax.set_title(short, fontsize=10, color=color, fontweight="bold")
    ax.tick_params(axis="x", labelsize=5)


def _plot_lognorm_fill(ax, median, ci, obs, color, alpha_fill, alpha_line):
    """Plot analytical lognormal fill from median + CI95."""
    d = _ci_to_lognorm(median, ci)
    if not d:
        return
    all_bounds = [
        b for b in [*ci, *obs.get("post_ci95", []), obs.get("observed", 0)]
        if b and b > 0
    ]
    if not all_bounds:
        return
    x = np.geomspace(min(all_bounds) * 0.3, max(all_bounds) * 3, 200)
    ax.fill_between(x, d.pdf(x), alpha=alpha_fill, color=color)
    ax.plot(x, d.pdf(x), color=color, lw=0.8, alpha=alpha_line)
