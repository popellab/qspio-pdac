"""Side-by-side pre/post PPC band comparison across two SBI runs.

Reads predictive_summary.csv from two run dirs and plots per-target
[post_q05, post_q95] bands stacked (pre on top, post on bottom) with the
observed value marked. Color-coded by status flip:

    flipped_in  (red → green): was outside PPC, now inside
    stayed_in   (green → green): was inside, still inside
    stayed_out  (red → red): was outside, still outside
    flipped_out (green → red): was inside, now outside [REGRESSION]

Why this is a separate script, not a --compare-to flag on plot_ppc_grid:
auto-discovery from the cache for two-run comparisons is bug-prone
(cross-scenario, cross-time contamination — see PR #187 history). Forcing
both run dirs to be explicit guarantees the comparison uses the actual
posteriors from each run, not whatever's freshest in cache.

Usage:
    # Full 4-quadrant comparison across all common targets:
    python scripts/plot_ppc_compare.py \\
        --pre-run-dir figures/sbi_multi_hvasc_v2 \\
        --post-run-dir figures/sbi_multi

    # Focus mode: only show targets that changed status or match a keyword:
    python scripts/plot_ppc_compare.py \\
        --pre-run-dir figures/sbi_multi_hvasc_v2 \\
        --post-run-dir figures/sbi_multi \\
        --focus-keywords m1_m2 m2tam IL10 cd8_density

    # Only flipped (in or out) targets:
    python scripts/plot_ppc_compare.py \\
        --pre-run-dir figures/sbi_multi_hvasc_v2 \\
        --post-run-dir figures/sbi_multi \\
        --only-flipped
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


def _short_label(obs: str) -> str:
    return (obs.replace("baseline_no_treatment/", "BASE/")
               .replace("gvax_nivo_neoadjuvant_zheng2022/", "GV+NV/")
               .replace("gvax_neoadjuvant_zheng2022/", "GVAX/")
               .replace("clinical_progression/", "CLIN/"))


def status_row(row) -> str:
    """'in' if obs in [post_q05, post_q95], 'out' otherwise."""
    try:
        if row["post_q05_raw"] <= row["obs_raw"] <= row["post_q95_raw"]:
            return "in"
        return "out"
    except Exception:
        return "na"


def classify_flip(pre_status: str, post_status: str) -> str:
    return {
        ("out", "in"):  "flipped_in",
        ("in",  "in"):  "stayed_in",
        ("out", "out"): "stayed_out",
        ("in",  "out"): "flipped_out",
    }.get((pre_status, post_status), "na")


def load_summary(run_dir: Path) -> pd.DataFrame:
    summ_path = run_dir / "predictive_summary.csv"
    if not summ_path.exists():
        raise FileNotFoundError(f"missing predictive_summary.csv at {summ_path}")
    df = pd.read_csv(summ_path).set_index("observable")
    df["status"] = df.apply(status_row, axis=1)
    return df


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--pre-run-dir",  type=Path, required=True,
                    help="Run directory for the pre-fix state.")
    ap.add_argument("--post-run-dir", type=Path, required=True,
                    help="Run directory for the post-fix state.")
    ap.add_argument("--output", type=Path, default=None,
                    help="Output stem (writes <stem>.pdf + .svg). "
                         "Default: /tmp/ppc_compare_<pre>_vs_<post>_<date>")
    ap.add_argument("--focus-keywords", nargs="*", default=None,
                    help="Substring keywords; if set, only targets matching "
                         "at least one keyword OR with flipped status are plotted.")
    ap.add_argument("--only-flipped", action="store_true",
                    help="Show only targets that changed status (flipped_in/out).")
    ap.add_argument("--png", action="store_true", help="Also write PNG.")
    args = ap.parse_args()

    print(f"=== plot_ppc_compare ===")
    print(f"  pre:  {args.pre_run_dir}")
    print(f"  post: {args.post_run_dir}")

    pre  = load_summary(args.pre_run_dir)
    post = load_summary(args.post_run_dir)
    print(f"  pre  targets: {len(pre)}")
    print(f"  post targets: {len(post)}")

    common = pre.index.intersection(post.index)
    pre_only  = pre.index.difference(post.index)
    post_only = post.index.difference(pre.index)
    print(f"  common: {len(common)}    pre-only: {len(pre_only)}    post-only: {len(post_only)}")
    if len(pre_only):
        print(f"  WARN: dropped {len(pre_only)} pre-only targets (no post counterpart):")
        for o in sorted(pre_only)[:5]:
            print(f"    - {o}")
        if len(pre_only) > 5:
            print(f"    ... and {len(pre_only)-5} more")
    if len(post_only):
        print(f"  WARN: dropped {len(post_only)} post-only targets (no pre counterpart):")
        for o in sorted(post_only)[:5]:
            print(f"    - {o}")
        if len(post_only) > 5:
            print(f"    ... and {len(post_only)-5} more")

    flips = pd.DataFrame({
        "observable": common,
        "pre_status":  [pre.loc[o, "status"]  for o in common],
        "post_status": [post.loc[o, "status"] for o in common],
    })
    flips["flip"] = flips.apply(lambda r: classify_flip(r["pre_status"], r["post_status"]), axis=1)
    flips = flips.set_index("observable")
    print()
    print(flips["flip"].value_counts().to_string())

    # Target selection
    if args.only_flipped:
        focus = flips[flips["flip"].isin(["flipped_in", "flipped_out"])].index.tolist()
        title_mode = "flipped targets only"
    elif args.focus_keywords:
        kw_hits = [o for o in common if any(k in o for k in args.focus_keywords)]
        flipped = flips[flips["flip"].isin(["flipped_in", "flipped_out"])].index.tolist()
        focus = sorted(set(kw_hits) | set(flipped))
        title_mode = f"focus={args.focus_keywords} ∪ flipped"
    else:
        focus = sorted(common)
        title_mode = "all common targets"
    print(f"  → plotting {len(focus)} targets ({title_mode})")

    if not focus:
        print("  nothing to plot.", file=sys.stderr)
        return 1

    if args.output is None:
        out_stem = f"ppc_compare_{args.pre_run_dir.name}_vs_{args.post_run_dir.name}_{date.today().isoformat()}"
        args.output = Path("/tmp") / out_stem

    # Figure
    n = len(focus)
    fig, axes = plt.subplots(n, 1, figsize=(11, 0.55 * n + 1.5), squeeze=False)
    axes = axes.flatten()

    flip_color = {"flipped_in":  "tab:green",
                  "stayed_in":   "tab:olive",
                  "stayed_out":  "tab:red",
                  "flipped_out": "darkviolet"}
    flip_label = {"flipped_in":  "✓ FLIPPED IN",
                  "stayed_in":   "= stayed in",
                  "stayed_out":  "✗ stayed out",
                  "flipped_out": "⚠ FLIPPED OUT (regression)"}

    # Sort focus: flipped_in first, then flipped_out, then stayed_out, then stayed_in
    sort_order = {"flipped_in": 0, "flipped_out": 1, "stayed_out": 2, "stayed_in": 3, "na": 4}
    focus = sorted(focus, key=lambda o: (sort_order[flips.loc[o, "flip"]], o))

    for i, obs in enumerate(focus):
        ax = axes[i]
        pre_r, post_r = pre.loc[obs], post.loc[obs]
        obs_v = pre_r["obs_raw"]
        flip = flips.loc[obs, "flip"]

        pre_q05,  pre_q95  = pre_r["post_q05_raw"],  pre_r["post_q95_raw"]
        post_q05, post_q95 = post_r["post_q05_raw"], post_r["post_q95_raw"]

        vals_all = np.array([pre_q05, pre_q95, post_q05, post_q95, obs_v])
        vals_all = vals_all[np.isfinite(vals_all)]
        use_log = (vals_all > 0).all() and (vals_all.max() / max(vals_all.min(), 1e-30)) > 100

        pre_color  = "tab:red"   if pre_r["status"]  == "out" else "tab:green"
        post_color = "tab:red"   if post_r["status"] == "out" else "tab:green"

        ax.hlines(0.7, pre_q05,  pre_q95,  color=pre_color,  lw=6, alpha=0.65)
        ax.hlines(0.3, post_q05, post_q95, color=post_color, lw=6, alpha=0.85)
        ax.scatter([pre_r["post_med_raw"]],  [0.7], color=pre_color,  s=14, zorder=3)
        ax.scatter([post_r["post_med_raw"]], [0.3], color=post_color, s=14, zorder=3)
        ax.axvline(obs_v, color="black", lw=1.4, zorder=2)

        if use_log:
            ax.set_xscale("log")
        ax.set_yticks([0.3, 0.7])
        ax.set_yticklabels(["post", "pre"], fontsize=8)
        ax.set_ylim(0, 1)

        if use_log:
            ax.set_xlim(min(vals_all) * 0.5, max(vals_all) * 2.0)
        else:
            span = max(vals_all) - min(vals_all)
            pad = max(abs(min(vals_all)) * 0.2, span * 0.05)
            ax.set_xlim(min(vals_all) - pad, max(vals_all) + pad)

        ax.set_title(f"{_short_label(obs)}   [{flip_label[flip]}]",
                     fontsize=8, loc="left", color=flip_color[flip])
        ax.tick_params(axis="x", labelsize=7)
        ax.grid(True, axis="x", linestyle=":", alpha=0.3)

    # Header above first subplot
    headline_counts = flips.loc[focus, "flip"].value_counts().to_dict()
    summary_bits = []
    for k in ("flipped_in", "stayed_in", "stayed_out", "flipped_out"):
        if k in headline_counts:
            summary_bits.append(f"{flip_label[k]}: {headline_counts[k]}")
    title = (f"Pre ({args.pre_run_dir.name}) vs Post ({args.post_run_dir.name}) "
             f"PPC bands — {title_mode}\n"
             f"{'   '.join(summary_bits)}")
    fig.suptitle(title, fontsize=11, fontweight="bold", y=1.005)

    legend_elements = [
        plt.Line2D([0], [0], color="tab:red",   lw=6, alpha=0.7, label="PPC band (obs OUT)"),
        plt.Line2D([0], [0], color="tab:green", lw=6, alpha=0.7, label="PPC band (obs IN)"),
        plt.Line2D([0], [0], color="black",     lw=1.4, label="observed value"),
        plt.Line2D([0], [0], marker="o", color="black", lw=0, markersize=4, label="posterior median"),
    ]
    fig.legend(handles=legend_elements, loc="lower center", ncol=4,
               bbox_to_anchor=(0.5, -0.005), fontsize=9)
    plt.tight_layout(rect=[0, 0.02, 1, 0.98])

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
