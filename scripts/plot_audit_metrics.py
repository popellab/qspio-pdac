"""Two trustworthy misspec-audit summaries: obs-vs-post tracking + shift-σ forest.

Avoids two traps I fell into the first time around:
  - `pred_log_span`, `max_abs_elasticity` from misspec_verdicts.csv only cover
    the 13 failing targets and are NaN-gating-noisy
  - `iqr_ratio` from predictive_summary.csv has extreme outliers > 700 (some
    targets' PPC is wider than prior predictive); "contraction" framing breaks
  - `n_post_valid` is a global count, not per-target — no variation to plot

Both plots below use only `predictive_summary.csv` columns that are
well-defined and comparable across targets: `obs_z`, `post_med_z`,
`shift_sigma`, plus the binary `in_90ci` from posterior_predictive_coverage.csv.

  Plot 1 — obs_z vs post_med_z scatter ("did SBI pull toward obs?"):
    x = obs_z       (observation, in prior-σ units relative to the model's
                     prior predictive — a fixed property of the target)
    y = post_med_z  (posterior median, in same prior-σ units)
    Diagonal y=x = perfect tracking (SBI moved median to obs)
    y=0 line = no movement from prior (posterior == prior)
    Color = in_90ci (green = obs inside 90% PPC CI, red = outside)

    Reading:
      points on diagonal, green → SBI identified and matched
      points on diagonal, red   → SBI moved correctly but PPC band stayed
                                  diffuse around obs (data weakly informative)
      points off diagonal (toward y=0), red → SBI didn't move; obs unreachable
      points off diagonal (overshot past x), red → SBI moved too far

  Plot 2 — shift_sigma forest plot:
    horizontal bars, sorted by |shift_sigma|, colored by in_90ci
    "where did SBI work hard, and where did the work pay off?"
    long red bars = SBI moved a lot but still missed
    long green bars = SBI moved a lot and succeeded
    short bars near zero = SBI barely moved (either prior was already right
                                              or data was uninformative)

All data from predictive_summary.csv + posterior_predictive_coverage.csv.
Vector PDF + SVG output by default.

Usage:
    python scripts/plot_audit_metrics.py                     # figures/sbi_multi/
    python scripts/plot_audit_metrics.py --run-dir figures/sbi_multi_hvasc_v2
    python scripts/plot_audit_metrics.py --output figures/sbi_multi/audit_post_m2_fix
"""
from __future__ import annotations

import argparse
import sys
from datetime import date
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def load_audit_frame(run_dir: Path) -> pd.DataFrame:
    """Join predictive_summary.csv with posterior_predictive_coverage.csv."""
    summ = pd.read_csv(run_dir / "predictive_summary.csv").set_index("observable")
    cov_path = run_dir / "diagnostics" / "posterior_predictive_coverage.csv"
    if cov_path.exists():
        cov = pd.read_csv(cov_path).set_index("observable")
        summ = summ.join(cov[["in_90ci", "p_value"]], how="left")
    else:
        summ["in_90ci"] = np.nan
        summ["p_value"] = np.nan
    summ["validity_frac"] = summ["n_post_valid"] / summ["n_post_valid"].max()
    return summ.reset_index()


def _short_label(obs: str) -> str:
    return (obs.replace("baseline_no_treatment/", "BASE/")
               .replace("gvax_nivo_neoadjuvant_zheng2022/", "GV+NV/")
               .replace("gvax_neoadjuvant_zheng2022/", "GVAX/")
               .replace("clinical_progression/", "CLIN/"))


def plot_tracking(df: pd.DataFrame, ax) -> None:
    """obs_z vs post_med_z — did SBI pull toward observation?"""
    d = df.dropna(subset=["obs_z", "post_med_z"]).copy()
    colors = d["in_90ci"].map({True: "tab:green", False: "tab:red"}).fillna("tab:gray")

    ax.scatter(d["obs_z"], d["post_med_z"], c=colors, s=40, alpha=0.7,
               edgecolors="black", linewidth=0.5)

    # Reference lines
    lim_lo = min(d["obs_z"].min(), d["post_med_z"].min(), -3)
    lim_hi = max(d["obs_z"].max(), d["post_med_z"].max(), 3)
    ax.plot([lim_lo, lim_hi], [lim_lo, lim_hi], "k--", lw=0.8, alpha=0.5,
            label="y=x (perfect tracking)")
    ax.axhline(0, color="black", lw=0.5, alpha=0.4, label="y=0 (posterior = prior)")
    ax.set_xlim(lim_lo, lim_hi); ax.set_ylim(lim_lo, lim_hi)

    # Annotate targets that didn't track well (obs far from prior, but post stuck near 0)
    flagged = d[((d["obs_z"].abs() >= 1.5) &
                 (d["in_90ci"].fillna(True) == False))]
    # Also annotate the most extreme |obs_z| points regardless
    extreme = d.nlargest(5, "obs_z", keep="all")
    extreme_lo = d.nsmallest(5, "obs_z", keep="all")
    to_label = pd.concat([flagged, extreme, extreme_lo]).drop_duplicates(subset=["observable"])
    for _, r in to_label.iterrows():
        label = _short_label(r["observable"])
        if len(label) > 35:
            label = label[:33] + "…"
        ax.annotate(label, (r["obs_z"], r["post_med_z"]),
                    xytext=(4, 2), textcoords="offset points",
                    fontsize=6, alpha=0.85)

    ax.set_xlabel("obs_z  (observation in prior-σ units — fixed target property)", fontsize=10)
    ax.set_ylabel("post_med_z  (posterior median in prior-σ units — how far SBI moved)",
                  fontsize=10)
    ax.set_title("Did SBI pull toward the observation?  "
                 "(diagonal = perfect tracking; y=0 = stayed at prior)",
                 fontsize=11)
    ax.grid(True, linestyle=":", alpha=0.25)

    legend = [
        plt.Line2D([0],[0], marker="o", color="w", markerfacecolor="tab:green",
                   markersize=8, label="obs in 90% PPC CI"),
        plt.Line2D([0],[0], marker="o", color="w", markerfacecolor="tab:red",
                   markersize=8, label="obs outside 90% PPC CI"),
        plt.Line2D([0],[0], marker="o", color="w", markerfacecolor="tab:gray",
                   markersize=8, label="no coverage data"),
        plt.Line2D([0],[0], color="black", lw=0.8, ls="--", label="y=x (perfect)"),
        plt.Line2D([0],[0], color="black", lw=0.5, alpha=0.4, label="y=0 (no update)"),
    ]
    ax.legend(handles=legend, loc="upper left", fontsize=7, framealpha=0.9)


def plot_forest(df: pd.DataFrame, ax) -> None:
    """Shift_sigma per target, sorted by |shift_sigma|, colored by PPC coverage."""
    d = df.dropna(subset=["shift_sigma"]).copy()
    d = d.assign(abs_shift=d["shift_sigma"].abs()).sort_values("abs_shift")
    y = np.arange(len(d))
    colors = d["in_90ci"].map({True: "tab:green", False: "tab:red"}).fillna("tab:gray")

    ax.barh(y, d["shift_sigma"], color=colors, alpha=0.7, edgecolor="none")
    ax.set_yticks(y)
    ax.set_yticklabels([_short_label(o)[:50] for o in d["observable"]], fontsize=5)
    ax.axvline(0, color="black", lw=0.5)
    for thr in [-2, -1, 1, 2]:
        ax.axvline(thr, color="black", lw=0.4, ls=":", alpha=0.4)
    ax.set_xlabel("shift_sigma  (post_med − prior_med, in prior-σ units; "
                  "positive = SBI pulled posterior to the right)", fontsize=9)
    ax.set_title("Per-target shift forest — where did SBI work hard, and did it pay off?  "
                 "(green = ended in 90% PPC CI; red = still missed)",
                 fontsize=11)
    ax.grid(True, axis="x", linestyle=":", alpha=0.3)

    # Headline counts
    n_green = (d["in_90ci"] == True).sum()
    n_red = (d["in_90ci"] == False).sum()
    n_gray = d["in_90ci"].isna().sum()
    big_moves = (d["abs_shift"] >= 1.0).sum()
    ax.text(0.98, 0.02,
            f"|shift|≥1σ: {big_moves}    "
            f"PPC covers obs: {n_green}    "
            f"PPC misses: {n_red}    "
            f"no cov data: {n_gray}",
            transform=ax.transAxes, ha="right", va="bottom",
            fontsize=8, alpha=0.9,
            bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="gray"))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--run-dir", type=Path, default=None,
                    help="SBI run directory (default: <cwd>/figures/sbi_multi/)")
    ap.add_argument("--output", type=Path, default=None,
                    help="Output stem (writes <stem>.pdf + .svg). "
                         "Default: <run-dir>/audit_metrics_<date>")
    ap.add_argument("--png", action="store_true", help="Also write PNG.")
    args = ap.parse_args()

    if args.run_dir is None:
        args.run_dir = Path.cwd() / "figures" / "sbi_multi"
    if args.output is None:
        args.output = args.run_dir / f"audit_metrics_{date.today().isoformat()}"
    args.output.parent.mkdir(parents=True, exist_ok=True)

    print(f"=== plot_audit_metrics ===")
    print(f"  run dir:  {args.run_dir}")
    print(f"  output:   {args.output}.{{pdf,svg}}")

    if not (args.run_dir / "predictive_summary.csv").exists():
        print(f"ERROR: missing predictive_summary.csv under {args.run_dir}", file=sys.stderr)
        return 1

    df = load_audit_frame(args.run_dir)
    print(f"  loaded {len(df)} targets")

    # Two-panel figure: quadrant on top (taller), validity bars on bottom (scales w/ N)
    n_targets = len(df)
    fig_h = 9 + 0.16 * n_targets
    fig = plt.figure(figsize=(12, fig_h))
    gs = fig.add_gridspec(2, 1, height_ratios=[7, max(4, 0.16 * n_targets)], hspace=0.25)
    ax1 = fig.add_subplot(gs[0])
    ax2 = fig.add_subplot(gs[1])

    plot_tracking(df, ax1)
    plot_forest(df, ax2)

    fig.suptitle(f"Misspec audit summary — {args.run_dir.name}", fontsize=13,
                 fontweight="bold", y=0.995)
    plt.tight_layout(rect=[0, 0, 1, 0.99])

    for ext in ("pdf", "svg"):
        out = Path(f"{args.output}.{ext}")
        fig.savefig(out, bbox_inches="tight")
        print(f"  → {out}")
    if args.png:
        out = Path(f"{args.output}.png")
        fig.savefig(out, dpi=120, bbox_inches="tight")
        print(f"  → {out}")
    plt.close(fig)
    return 0


if __name__ == "__main__":
    sys.exit(main())
