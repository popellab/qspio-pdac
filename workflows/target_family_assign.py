"""Fit each real target with its ASSIGNED family and record the parameters.

The family per target is fixed by support and mechanism (see
``target_family_fit.assigned_family``): lognormal for the ``_fc_`` ratios,
beta for the ``_pct_`` fractions of nucleated cells. It is deliberately NOT
chosen per target by model selection -- at n=6-16 the candidates are
indistinguishable (median dAIC to second-best 0.04, and the two best-powered
targets tie to two decimals), so a per-row winner would be noise. Run
``target_family_fit`` for the comparison that establishes this.

Emits the fitted parameters, which are the point: these are the marginal
families a virtual population is generated against.

    python -m workflows.target_family_assign
"""

from __future__ import annotations

import argparse
import re
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy import stats

from workflows.make_marginal_targets import CAL_DIRS, _observed_targets
from workflows.run_config import DEFAULT_SCENARIOS as SCENARIOS

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from workflows.target_family_fit import CSV, assigned_family, _fits

PARAM_NAMES = {"lognormal": ("shape", "loc", "scale"), "beta": ("a", "b", "loc", "scale")}

_FAM_RE = re.compile(
    r"(LogNormal|Beta|Gamma|Normal|Uniform|cohort_mixture|split_lognormal|empirical_population)"
)


def synthesized_families() -> dict[str, str]:
    """Which parametric family each synthesized target's distribution_code used.

    Read off the code rather than fitted, because for a synthesized target the
    samples ARE draws from that family -- fitting one would just recover what was
    put in. `split_lognormal` is hand-rolled inline (circulating_cd8_count uses a
    two-piece lognormal per NLR subgroup, since a single median-pinned lognormal
    cannot honour both reported quartiles), so it is matched by name.
    """
    out: dict[str, str] = {}
    for d in CAL_DIRS:
        for yp in Path(d).glob("*.yaml"):
            try:
                y = yaml.safe_load(yp.read_text()) or {}
            except yaml.YAMLError:
                continue
            tid = y.get("calibration_target_id") or y.get("test_statistic_id")
            code = (y.get("empirical_data", {}) or {}).get("distribution_code", "") or ""
            fams = sorted(set(_FAM_RE.findall(code)) - {"empirical_population"})
            if tid:
                out[tid] = "+".join(fams) if fams else "custom"
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default="figures/vpop_assigned_fits.png")
    ap.add_argument("--params-out", default="calibration_targets/vpop_marginal_fits.csv")
    args = ap.parse_args()

    df = pd.read_csv(CSV)
    df["vals"] = df["values"].apply(
        lambda s: [float(x) for x in s.split(";")] if isinstance(s, str) else []
    )
    # Real rows first (fitted from patients), then synthesized (the family the
    # extraction chose). Sorting this way puts everything backed by actual
    # per-patient data at the top of the grid.
    df = df.sort_values(
        ["kind", "observable"], key=lambda s: s.map({"real": 0, "synthesized": 1}) if s.name == "kind" else s
    ).reset_index(drop=True)

    syn_fams = synthesized_families()
    _, observed, _ = _observed_targets(list(SCENARIOS))

    ncol = 4
    nrow = int(np.ceil(len(df) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.1 * ncol, 2.5 * nrow))
    axes = np.atleast_1d(axes).ravel()
    for ax in axes[len(df):]:
        ax.set_visible(False)

    rows = []
    for ax, (_, row) in zip(axes, df.iterrows()):
        obs = row["observable"]

        if row["kind"] == "real":
            # Fitted from the patients, so draw the fitted density and the data.
            v = np.asarray(row["vals"], float)
            fam = assigned_family(obs)
            f = _fits(v, fam == "beta").get(fam)
            if f is None:
                ax.set_visible(False)
                continue
            pos = v[v > 0]
            n_cens = int((v <= 0).sum())
            grid = np.logspace(np.log10(pos.min() / 3.0), np.log10(v.max() * 2.0), 500)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                # Density w.r.t. log x, so area on the page reads as probability
                # and a shape parameter < 1 is not a spike at the origin.
                y = grid * f["pdf"](grid)
            color = "C1" if fam == "lognormal" else "C4"
            ax.plot(grid, y, lw=1.6, color=color)
            ax.fill_between(grid, 0, y, color=color, alpha=0.18)
            ax.plot(pos, np.zeros_like(pos), "o", ms=4, color="0.2", alpha=0.8,
                    clip_on=False, zorder=5)
            if n_cens:
                ax.plot([f["lod"]] * n_cens, [0] * n_cens, "v", ms=5, mfc="none",
                        color="C3", clip_on=False, zorder=6)
            sub = f"{fam}  ·  n={len(v)}" + (f"  ·  {n_cens} censored" if n_cens else "")

            rec = {"scenario": row["scenario"], "observable": obs, "kind": "real",
                   "family": fam, "n": len(v), "n_censored": n_cens,
                   "lod": f["lod"], "aic": f["aic"]}
            rec.update(dict(zip(PARAM_NAMES[fam], f["params"])))
            rows.append(rec)
        else:
            # Synthesized: the samples ARE the family, so histogram them rather
            # than fit. No patient dots exist to draw -- that absence is the
            # point, and the grey fill marks these as assumption, not data.
            a = np.asarray(observed[f"{row['scenario']}/{obs}"], float)
            a = a[np.isfinite(a) & (a > 0)]
            if a.size < 10:
                ax.set_visible(False)
                continue
            lo, hi = np.percentile(a, 0.1), np.percentile(a, 99.9)
            edges = np.logspace(np.log10(lo / 1.5), np.log10(hi * 1.5), 60)
            ax.hist(a, bins=edges, density=True, weights=None,
                    color="0.45", alpha=0.35, histtype="stepfilled")
            ax.hist(a, bins=edges, density=True, color="0.25", histtype="step", lw=1.2)
            for q, ls in ((25, ":"), (50, "-"), (75, ":")):
                ax.axvline(np.percentile(a, q), color="C0", lw=1.1, ls=ls, alpha=0.8)
            sub = f"{syn_fams.get(obs, '?')}  ·  n_pub={row['n_published']}  ·  NO per-patient data"
            rows.append({"scenario": row["scenario"], "observable": obs,
                         "kind": "synthesized", "family": syn_fams.get(obs, "?"),
                         "n": row["n_published"]})

        ax.set_xscale("log")
        ax.set_yticks([])
        ax.set_ylim(bottom=0)
        ax.tick_params(labelsize=6)
        ax.set_title(f"{obs[:44]}\n{sub}", fontsize=7,
                     color="0.35" if row["kind"] == "synthesized" else "black")

    # One multi-line suptitle rather than stacked fig.text calls: on a figure
    # this tall, hand-placed y-fractions collide.
    n_real = int((df.kind == "real").sum())
    fig.suptitle(
        f"Marginal families for all {len(df)} VPop targets   ·   "
        f"{n_real} fitted from real patients, {len(df) - n_real} synthesized\n"
        "COLOUR = fitted from per-patient data   "
        "(orange = lognormal, fold-change ratios · purple = beta, bounded fractions "
        "· dots = patients · ▽ = below detection)\n"
        "GREY = synthesized — the family the extraction assumed from a published "
        "median+CI95, no patients were observed   (blue lines = q25 / median / q75)",
        fontsize=10, y=0.9985, va="top", linespacing=1.9,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.9855))
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.out, dpi=130)
    print(f"wrote {args.out}")

    out = pd.DataFrame(rows)
    out.to_csv(args.params_out, index=False)
    print(f"wrote {args.params_out}  ({len(out)} targets)")
    print()
    print(out.groupby("family").size().to_string())


if __name__ == "__main__":
    main()
