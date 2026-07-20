"""Fit each real target with its ASSIGNED family and record the parameters.

The family per target is fixed by support and mechanism (see
``vpop_fit_families.assigned_family``): lognormal for the ``_fc_`` ratios,
beta for the ``_pct_`` fractions of nucleated cells. It is deliberately NOT
chosen per target by model selection -- at n=6-16 the candidates are
indistinguishable (median dAIC to second-best 0.04, and the two best-powered
targets tie to two decimals), so a per-row winner would be noise. Run
``vpop_fit_families`` for the comparison that establishes this.

Emits the fitted parameters, which are the point: these are the marginal
families a virtual population is generated against.

    python -m workflows.vpop_fit_assigned
"""

from __future__ import annotations

import argparse
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from workflows.vpop_fit_families import CSV, assigned_family, _fits

PARAM_NAMES = {"lognormal": ("shape", "loc", "scale"), "beta": ("a", "b", "loc", "scale")}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default="figures/vpop_assigned_fits.png")
    ap.add_argument("--params-out", default="calibration_targets/vpop_marginal_fits.csv")
    args = ap.parse_args()

    df = pd.read_csv(CSV)
    df["vals"] = df["values"].apply(
        lambda s: [float(x) for x in s.split(";")] if isinstance(s, str) else []
    )
    real = df[df.kind == "real"].sort_values(["observable"]).reset_index(drop=True)

    ncol = 4
    nrow = int(np.ceil(len(real) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.1 * ncol, 2.5 * nrow))
    axes = np.atleast_1d(axes).ravel()
    for ax in axes[len(real):]:
        ax.set_visible(False)

    rows = []
    for ax, (_, row) in zip(axes, real.iterrows()):
        v = np.asarray(row["vals"], float)
        fam = assigned_family(row["observable"])
        unit_support = fam == "beta"
        fits = _fits(v, unit_support)
        f = fits.get(fam)
        if f is None:
            ax.set_visible(False)
            continue

        pos = v[v > 0]
        n_cens = int((v <= 0).sum())
        grid = np.logspace(np.log10(pos.min() / 3.0), np.log10(v.max() * 2.0), 500)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            # Density w.r.t. log x, so area on the page reads as probability and
            # a shape parameter < 1 does not render as a spike at the origin.
            y = grid * f["pdf"](grid)

        color = "C1" if fam == "lognormal" else "C4"
        ax.plot(grid, y, lw=1.6, color=color)
        ax.fill_between(grid, 0, y, color=color, alpha=0.18)
        ax.plot(pos, np.zeros_like(pos), "o", ms=4, color="0.2", alpha=0.8,
                clip_on=False, zorder=5)
        if n_cens:
            ax.plot([f["lod"]] * n_cens, [0] * n_cens, "v", ms=5, mfc="none",
                    color="C3", clip_on=False, zorder=6)
        ax.set_xscale("log")
        ax.set_yticks([])
        ax.set_ylim(bottom=0)
        ax.tick_params(labelsize=6)
        ax.set_title(
            f"{row['observable'][:44]}\n{fam}  ·  n={len(v)}"
            f"{f'  ·  {n_cens} censored' if n_cens else ''}",
            fontsize=7,
        )

        rec = {"scenario": row["scenario"], "observable": row["observable"],
               "family": fam, "n": len(v), "n_censored": n_cens,
               "lod": f["lod"], "aic": f["aic"]}
        rec.update(dict(zip(PARAM_NAMES[fam], f["params"])))
        rows.append(rec)

    fig.suptitle(
        "Assigned marginal families  ·  lognormal for fold-change ratios, "
        "beta for bounded fractions  ·  dots = patients, ▽ = below detection",
        fontsize=11, y=0.998,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.985))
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
