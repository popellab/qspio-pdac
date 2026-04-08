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
# Inference DAG
# ---------------------------------------------------------------------------


def plot_inference_dag(
    submodel_dir: Path,
    output_dir: Path,
) -> Path | None:
    """Draw the full component inference DAG.

    Top-to-bottom stage flow. Every component is shown. Each component
    cluster contains parameter nodes (boxes) and target nodes (ellipses)
    with edges showing which targets constrain which parameters.
    Independent single-target components are arranged in a grid sub-cluster.
    """
    import graphviz
    import yaml as _yaml

    from maple.core.calibration.inference_comparison import (
        _build_stage_dag,
        _find_components_lightweight,
        _lightweight_parse,
    )
    from maple.core.calibration.parameter_groups import load_parameter_groups

    param_groups = load_parameter_groups(submodel_dir / "parameter_groups.yaml")
    if not param_groups.cascade_cuts:
        return None

    # Parse targets — _lightweight_parse accepts dicts or raw YAML strings
    lightweight_targets = []
    for yf in sorted(submodel_dir.glob("*_PDAC_deriv*.yaml")):
        try:
            with open(yf) as f:
                data = _yaml.safe_load(f)
            lt = _lightweight_parse(data)
            if lt is not None:
                lt["filename"] = yf.name
                lightweight_targets.append(lt)
        except Exception:
            continue

    cascade_cut_params = frozenset(param_groups.cascade_cut_params)
    components = _find_components_lightweight(
        lightweight_targets, param_groups, cascade_cut_params
    )
    active = [c for c in components if c["target_filenames"]]
    stages, cascade_edges = _build_stage_dag(
        active, param_groups.cascade_cuts, lightweight_targets
    )

    if len(stages) <= 1:
        return None

    # Build lookups
    fname_to_tid = {lt["filename"]: lt["target_id"] for lt in lightweight_targets}
    fname_to_params = {lt["filename"]: lt["qsp_params"] for lt in lightweight_targets}
    fname_to_type = {}
    for lt in lightweight_targets:
        try:
            with open(submodel_dir / lt["filename"]) as f:
                data = _yaml.safe_load(f)
            fname_to_type[lt["filename"]] = (
                data.get("calibration", {}).get("forward_model", {}).get("type", "?")
            )
        except Exception:
            fname_to_type[lt["filename"]] = "?"

    type_short = {"custom_ode": "ODE", "algebraic": "alg", "direct_fit": "fit",
                  "steady_state_ratio": "SS", "power_law": "pow"}

    def _short_tid(tid):
        s = tid.replace("_PDAC_deriv001", "").replace("_PDAC_deriv002", "")
        return s[:28] + ".." if len(s) > 28 else s

    # Param → group
    param_to_group = {}
    if param_groups.groups:
        for group in param_groups.groups:
            for m in group.members:
                param_to_group[m.name] = group.group_id

    def _param_node_id(ci, param):
        return f"p_{ci}_{param}"

    def _target_node_id(ci, tid):
        return f"t_{ci}_{tid}"

    def _param_color(param):
        if param in cascade_cut_params:
            return "#ffcdd2", "#c62828"
        if param in param_to_group:
            return "#e8eaf6", "#3949ab"
        return "#ffffff", "#888888"

    # Identify cascade-involved components (multi-target or in cascade/group)
    cascade_involved = set()
    for edge_info in cascade_edges.values():
        cascade_involved.add(edge_info["upstream_comp"])
        cascade_involved.update(edge_info["downstream_comps"])
    if param_groups.groups:
        for group in param_groups.groups:
            member_names = {m.name for m in group.members}
            for ci, comp in enumerate(active):
                if comp["params"] & member_names:
                    cascade_involved.add(ci)

    method_colors = {"NUTS": ("#e8f5e9", "#388e3c"), "NPE": ("#e3f2fd", "#1565c0")}

    def _comp_method(comp):
        has_ode = any(fname_to_type.get(fn, "?") == "custom_ode" for fn in comp["target_filenames"])
        return "NPE" if has_ode else "NUTS"

    def _render_stage_graph(sx, stage_cis):
        """Render a single stage as its own graphviz graph → PNG bytes."""
        involved = [ci for ci in stage_cis if ci in cascade_involved]
        independent = [ci for ci in stage_cis if ci not in cascade_involved]

        g = graphviz.Digraph(
            f"stage_{sx}",
            graph_attr={
                "rankdir": "TB", "fontname": "Helvetica", "fontsize": "11",
                "bgcolor": "transparent", "nodesep": "0.2", "ranksep": "0.4",
                "label": f"Stage {sx}", "labelloc": "t", "labeljust": "l",
                "fontcolor": "#555555", "fontname": "Helvetica Bold",
            },
            node_attr={"fontname": "Helvetica", "fontsize": "8"},
            edge_attr={"fontname": "Helvetica", "fontsize": "7"},
        )

        # Cascade-involved components
        for ci in involved:
            comp = active[ci]
            method = _comp_method(comp)
            mbg, mborder = method_colors[method]
            with g.subgraph(name=f"cluster_comp{ci}") as csg:
                csg.attr(label="", style="rounded,filled", fillcolor=mbg, color=mborder)
                for param in sorted(comp["params"]):
                    bg, border = _param_color(param)
                    csg.node(
                        _param_node_id(ci, param), label=param, shape="box",
                        style="rounded,filled", fillcolor=bg, color=border,
                        fontsize="7", fontcolor="#222222",
                        width="0", height="0", margin="0.05,0.02",
                    )
                for fn in comp["target_filenames"]:
                    tid = fname_to_tid.get(fn, fn)
                    fm = type_short.get(fname_to_type.get(fn, "?"), "?")
                    csg.node(
                        _target_node_id(ci, tid),
                        label=f"{_short_tid(tid)}\n[{fm}]",
                        shape="ellipse", style="filled",
                        fillcolor="#fff9c4", color="#f9a825",
                        fontsize="6", fontcolor="#555555",
                        width="0", height="0", margin="0.04,0.02",
                    )
                for fn in comp["target_filenames"]:
                    tid = fname_to_tid.get(fn, fn)
                    for param in fname_to_params.get(fn, set()):
                        if param in comp["params"]:
                            csg.edge(
                                _target_node_id(ci, tid), _param_node_id(ci, param),
                                color="#bdbdbd", style="solid",
                                penwidth="0.5", arrowsize="0.4",
                            )

        # Group edges within this stage
        if param_groups.groups:
            stage_comp_set = set(stage_cis)
            for group in param_groups.groups:
                members = sorted(m.name for m in group.members)
                locs = []
                for ci in stage_cis:
                    if ci not in cascade_involved:
                        continue
                    for m in members:
                        if m in active[ci]["params"]:
                            locs.append((ci, m))
                seen = set()
                for i in range(len(locs)):
                    for j in range(i + 1, len(locs)):
                        ci_a, m_a = locs[i]
                        ci_b, m_b = locs[j]
                        key = tuple(sorted([(ci_a, m_a), (ci_b, m_b)]))
                        if key in seen:
                            continue
                        seen.add(key)
                        g.edge(
                            _param_node_id(ci_a, m_a), _param_node_id(ci_b, m_b),
                            label=f" {group.group_id} " if i == 0 and j == 1 else "",
                            color="#7e57c2", fontcolor="#7e57c2",
                            style="dotted", dir="none", penwidth="1.0", fontsize="6",
                        )

        # Independent components as HTML grid
        if independent:
            ncols = 6
            rows_html = []
            for idx in range(0, len(independent), ncols):
                chunk = independent[idx:idx + ncols]
                cells = []
                for ci in chunk:
                    comp = active[ci]
                    method = _comp_method(comp)
                    cell_bg = method_colors[method][0]
                    params = sorted(comp["params"])
                    tids = [fname_to_tid.get(fn, fn) for fn in comp["target_filenames"]]
                    param_lines = "".join(f'<FONT POINT-SIZE="6">{p}</FONT><BR/>' for p in params)
                    target_lines = "".join(
                        f'<FONT POINT-SIZE="5" COLOR="#888"><I>{_short_tid(t)}</I></FONT><BR/>'
                        for t in tids
                    )
                    cells.append(
                        f'<TD BGCOLOR="{cell_bg}" BORDER="1" CELLPADDING="3" ALIGN="LEFT">'
                        f"{param_lines}{target_lines}</TD>"
                    )
                while len(cells) < ncols:
                    cells.append('<TD BORDER="0"></TD>')
                rows_html.append("<TR>" + "".join(cells) + "</TR>")

            table_html = (
                f'<<TABLE BORDER="0" CELLBORDER="0" CELLSPACING="2" CELLPADDING="0">'
                f'<TR><TD COLSPAN="{ncols}" BGCOLOR="#757575" BORDER="1" CELLPADDING="3">'
                f'<FONT COLOR="white" POINT-SIZE="8"><B>'
                f"{len(independent)} independent components"
                f"</B></FONT></TD></TR>"
                + "".join(rows_html) + "</TABLE>>"
            )
            g.node("indep_grid", label=table_html, shape="plaintext")

        return g.pipe(format="png")

    # ── Render each stage, then compose vertically with matplotlib ──
    from io import BytesIO
    from PIL import Image

    stage_imgs = []
    for sx, stage_cis in enumerate(stages):
        png_bytes = _render_stage_graph(sx, stage_cis)
        stage_imgs.append(Image.open(BytesIO(png_bytes)))

    # Build cascade arrow labels for between-stage annotations
    cascade_labels = {}
    for param_name, edge_info in cascade_edges.items():
        uci = edge_info["upstream_comp"]
        for dci in edge_info["downstream_comps"]:
            # Find which stage transition this crosses
            for sx, scis in enumerate(stages):
                if uci in scis:
                    src_stage = sx
                if dci in scis:
                    dst_stage = sx
            key = (src_stage, dst_stage)
            cascade_labels.setdefault(key, []).append(param_name)

    # Compose: stages stacked vertically with cascade arrows between them
    arrow_gap = 60  # pixels for arrow annotation between stages
    total_w = max(img.width for img in stage_imgs)
    total_h = sum(img.height for img in stage_imgs) + arrow_gap * (len(stage_imgs) - 1)

    # Add space for legend on the right
    legend_w = 220
    fig_w = total_w + legend_w
    dpi = 150
    fig, ax = plt.subplots(1, 1, figsize=(fig_w / dpi, total_h / dpi), dpi=dpi)
    ax.set_xlim(0, fig_w)
    ax.set_ylim(total_h, 0)
    ax.axis("off")

    y_offset = 0
    stage_y_centers = []
    for i, img in enumerate(stage_imgs):
        # Center horizontally
        x_offset = (total_w - img.width) // 2
        ax.imshow(np.array(img), extent=[x_offset, x_offset + img.width,
                                          y_offset + img.height, y_offset],
                  aspect="auto")
        stage_y_centers.append(y_offset + img.height)
        y_offset += img.height + arrow_gap

    # Draw cascade arrows between stages
    for (src_s, dst_s), params in cascade_labels.items():
        if src_s >= len(stage_y_centers) or dst_s < 1:
            continue
        y_start = stage_y_centers[src_s]
        y_end = y_start + arrow_gap
        x_mid = total_w / 2
        ax.annotate(
            "", xy=(x_mid, y_end - 5), xytext=(x_mid, y_start + 5),
            arrowprops=dict(arrowstyle="-|>", color="#d32f2f", lw=2.5),
        )
        label = ", ".join(params)
        ax.text(x_mid + 10, (y_start + y_end) / 2, label,
                fontsize=7, color="#d32f2f", fontstyle="italic",
                va="center", ha="left")

    # Legend on the right side
    leg_x = total_w + 15
    leg_y = 30
    ax.text(leg_x, leg_y, "Legend", fontsize=9, fontweight="bold", color="#555", va="top")
    leg_y += 22

    legend_items = [
        ("box", "#ffffff", "#888888", "parameter"),
        ("box", "#ffcdd2", "#c62828", "cascade bridge"),
        ("box", "#e8eaf6", "#3949ab", "grouped param"),
        ("ellipse", "#fff9c4", "#f9a825", "target"),
        ("box", "#e8f5e9", "#388e3c", "NUTS component"),
        ("box", "#e3f2fd", "#1565c0", "NPE component"),
    ]
    for shape, fc, ec, label in legend_items:
        from matplotlib.patches import FancyBboxPatch
        if shape == "ellipse":
            p = plt.Circle((leg_x + 8, leg_y + 5), 6, facecolor=fc, edgecolor=ec, lw=1)
        else:
            p = FancyBboxPatch((leg_x, leg_y), 16, 10, boxstyle="round,pad=1",
                               facecolor=fc, edgecolor=ec, lw=1)
        ax.add_patch(p)
        ax.text(leg_x + 22, leg_y + 5, label, fontsize=6.5, va="center", color="#333")
        leg_y += 18

    leg_y += 8
    edge_legends = [
        ("#d32f2f", "solid", 2.0, "cascade flow"),
        ("#7e57c2", "dotted", 1.0, "parameter group"),
        ("#bdbdbd", "solid", 0.5, "target → param"),
    ]
    ls_map = {"solid": "-", "dotted": ":"}
    for color, ls, lw, label in edge_legends:
        ax.plot([leg_x, leg_x + 18], [leg_y + 5, leg_y + 5],
                color=color, linestyle=ls_map.get(ls, "-"), linewidth=lw)
        ax.text(leg_x + 22, leg_y + 5, label, fontsize=6.5, va="center", color="#333")
        leg_y += 16

    plt.subplots_adjust(left=0, right=1, top=1, bottom=0)
    output_dir.mkdir(parents=True, exist_ok=True)
    out_path = output_dir / "inference_dag.png"
    fig.savefig(out_path, dpi=dpi, bbox_inches="tight", facecolor="white")
    plt.close(fig)

    # Also save SVG of the full graph (single graphviz render for interactivity)
    full_dot = graphviz.Digraph(
        "inference_dag_full",
        graph_attr={"rankdir": "TB", "fontname": "Helvetica", "bgcolor": "white",
                    "nodesep": "0.2", "ranksep": "0.4"},
    )
    full_dot.node("note", label="See inference_dag.png for the composed view",
                  shape="note", fontsize="10")
    svg_path = output_dir / "inference_dag"
    full_dot.render(svg_path, format="svg", cleanup=True)

    return out_path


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
