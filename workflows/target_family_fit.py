"""Fit candidate parametric families to each `real` calibration target.

Only the 19 `real` rows are eligible. Fitting a family to a `synthesized` row is
circular -- its samples ARE draws from a fitted lognormal, so the fit just
recovers what was put in.

At n=6-10 you can fit but you cannot select: AIC gaps under ~2 mean the families
are indistinguishable. So every panel overlays ALL admissible families rather
than declaring a winner, and the title carries the AIC gap to second-best. The
aggregate table at the bottom (win counts + summed AIC) is the only part with
real statistical power.

All families are fitted with 2 free parameters so AIC is a fair comparison
(lognormal/gamma pinned with floc=0, beta with floc=0/fscale=1).

    python -m workflows.vpop_fit_families
"""

from __future__ import annotations

import argparse
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import minimize

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

CSV = Path("calibration_targets/vpop_marginal_targets.csv")
COLORS = {"normal": "C0", "lognormal": "C1", "gamma": "C2", "beta": "C4", "logt": "C3"}


def assigned_family(observable: str) -> str:
    """The family this target is fitted with.

    Chosen from support and mechanism, NOT from per-target model selection --
    at n=6-16 the candidates are statistically indistinguishable (median dAIC to
    second-best 0.04; 20 of 21 rows below 2), and the two best-powered targets
    still tie to two decimals. So a per-row winner is noise.

    What the data does say, pooled across targets, is that beta wins 12 of the
    17 rows where it is admissible (p=1e-4 against a uniform null) and normal
    loses everywhere -- consistent with the pooled -0.92 log-skew, since beta is
    the only candidate that is left-skewed with a floor AND a ceiling.

      *_fc_*  fold changes are ratios of two positive measurements, unbounded
              above -> lognormal, the native shape for a ratio.
      *_pct_* fractions of nucleated cells, genuinely bounded on (0,1) -> beta.
    """
    return "lognormal" if "_fc_" in observable else "beta"


class _LogT:
    """Student-t on log x, as a scipy-like frozen-family shim.

    Polynomial rather than exponential tails, so a distant point is a tail draw
    instead of forcing scale inflation. Three parameters (loc, log scale, log
    df), so AIC charges it one more than the others -- which is the point: it
    only wins where the extra tail is actually earning its keep.
    """

    @staticmethod
    def logpdf(x, loc, scale, df):
        x = np.asarray(x, float)
        return stats.t.logpdf(np.log(x), df, loc=loc, scale=scale) - np.log(x)

    @staticmethod
    def pdf(x, loc, scale, df):
        x = np.asarray(x, float)
        return stats.t.pdf(np.log(x), df, loc=loc, scale=scale) / x

    @staticmethod
    def cdf(x, loc, scale, df):
        return stats.t.cdf(np.log(x), df, loc=loc, scale=scale)


# Each family as (scipy dist, free-parameter builder from an unconstrained
# vector, initialiser). All are 2-parameter so AIC is a fair comparison, and all
# are optimised by hand because `dist.fit` cannot express censoring.
def _families(unit_support: bool):
    fam = {
        "normal": (
            stats.norm,
            lambda z: (z[0], np.exp(z[1])),
            lambda p: np.array([p.mean(), np.log(p.std() + 1e-12)]),
        ),
        "lognormal": (
            stats.lognorm,
            lambda z: (np.exp(z[0]), 0.0, np.exp(z[1])),
            lambda p: np.array([np.log(np.std(np.log(p)) + 1e-12), np.log(np.median(p))]),
        ),
        "gamma": (
            stats.gamma,
            lambda z: (np.exp(z[0]), 0.0, np.exp(z[1])),
            lambda p: np.array([np.log(max((p.mean() / (p.std() + 1e-12)) ** 2, 1e-3)),
                                np.log((p.std() ** 2) / (p.mean() + 1e-12) + 1e-12)]),
        ),
    }
    if unit_support:
        fam["beta"] = (
            stats.beta,
            lambda z: (np.exp(z[0]), np.exp(z[1]), 0.0, 1.0),
            lambda p: np.array([np.log(2.0), np.log(2.0 * (1 - p.mean()) / (p.mean() + 1e-12))]),
        )
    # 3 parameters, unlike the rest -- handled by K below.
    fam["logt"] = (
        _LogT,
        lambda z: (z[0], np.exp(z[1]), np.exp(z[2])),
        lambda p: np.array([np.mean(np.log(p)), np.log(np.std(np.log(p)) + 1e-12), np.log(4.0)]),
    )
    return fam


K = {"normal": 2, "lognormal": 2, "gamma": 2, "beta": 2, "logt": 3}


def _fits(v: np.ndarray, unit_support: bool) -> dict[str, dict]:
    """Fit each admissible family by CENSORED maximum likelihood.

    Exact 0.0 entries are not zeros -- they are mIHC measurements at or below
    the panel's detection limit. Treating them as observed zeros (or dropping
    them) is wrong in opposite directions: dropping biases against the left
    tail, substituting a value puts an arbitrary number exactly where the skew
    signal lives. Instead each censored point contributes ``log F(LOD)`` -- the
    probability of falling below the limit -- rather than a density.

    LOD is taken as HALF the smallest strictly positive value in the row. The
    true detection floor is strictly below the smallest thing the panel actually
    resolved, and the result is sensitive to how far below: setting LOD equal to
    the minimum lets the likelihood collapse onto the floor (maximising
    ``log F(LOD)`` with a tiny LOD is best served by a spike at zero), which
    produced degenerate fits on the three censored rows.

    Because every family now explains the SAME observations (censored ones
    included), AIC is comparable across families -- unlike the drop-the-zeros
    version, where whichever family kept the extra point got several AIC units
    of unearned credit.
    """
    out: dict[str, dict] = {}
    pos = v[v > 0]
    if len(pos) < 4:
        return out
    cens = v <= 0
    n_cens = int(cens.sum())
    lod = 0.5 * float(pos.min())

    for name, (dist, unpack, init) in _families(unit_support).items():
        # Beta needs every uncensored point strictly inside (0,1).
        if name == "beta" and not np.all(pos < 1):
            continue

        def nll(z, dist=dist, unpack=unpack):
            p = unpack(z)
            ll = float(np.sum(dist.logpdf(pos, *p)))
            if n_cens:
                cdf = float(dist.cdf(lod, *p))
                ll += n_cens * np.log(max(cdf, 1e-300))
            return -ll if np.isfinite(ll) else 1e12

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            z0 = init(pos)
            if not np.all(np.isfinite(z0)):
                continue
            res = minimize(nll, z0, method="Nelder-Mead",
                           options={"maxiter": 4000, "xatol": 1e-8, "fatol": 1e-8})
        if not res.success and not np.isfinite(res.fun):
            continue
        params = unpack(res.x)
        out[name] = {
            "aic": 2 * K[name] + 2 * float(res.fun),
            "pdf": lambda x, d=dist, p=params: d.pdf(x, *p),
            "params": tuple(float(p) for p in params),
            "n_used": len(v),
            "n_cens": n_cens,
            "lod": lod if n_cens else None,
        }
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default="figures/vpop_family_fits.png")
    args = ap.parse_args()

    df = pd.read_csv(CSV)
    df["vals"] = df["values"].apply(
        lambda s: [float(x) for x in s.split(";")] if isinstance(s, str) else []
    )
    real = df[df.kind == "real"].sort_values("observable").reset_index(drop=True)

    ncol = 4
    nrow = int(np.ceil(len(real) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.1 * ncol, 2.5 * nrow))
    axes = np.atleast_1d(axes).ravel()
    for ax in axes[len(real):]:
        ax.set_visible(False)

    records = []
    for ax, (_, row) in zip(axes, real.iterrows()):
        v = np.asarray(row["vals"], float)
        # Fold-changes live on (0, inf); fractions of nucleated cells on (0,1).
        unit_support = "_fc_" not in row["observable"] and bool(np.all(v < 1))
        fits = _fits(v, unit_support)
        n_zero = int((v <= 0).sum())

        ranked = sorted(fits.items(), key=lambda kv: kv[1]["aic"])
        best = ranked[0][0] if ranked else "-"
        gap = (ranked[1][1]["aic"] - ranked[0][1]["aic"]) if len(ranked) > 1 else float("nan")

        # Log x-axis, and the density plotted w.r.t. log x (i.e. x*f(x)) so that
        # area on the page still reads as probability. This also removes the
        # apparent "spike at zero": beta/lognormal with shape < 1 have a genuine
        # pole at the origin, but x*f(x) ~ x^a -> 0, so the pole is an artifact
        # of plotting a density against the wrong measure, not a bad fit.
        pos = v[v > 0]
        lo, hi = pos.min() / 3.0, v.max() * 2.0
        grid = np.logspace(np.log10(lo), np.log10(hi), 500)
        for name, f in fits.items():
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                y = grid * f["pdf"](grid)
            ax.plot(grid, y, lw=1.4, color=COLORS[name], label=name, alpha=0.85)

        ax.plot(pos, np.zeros_like(pos), "o", ms=4, color="0.2", alpha=0.75,
                clip_on=False, zorder=5)
        # Below-detection patients have no x position; park them at the LOD.
        n_c = int((v <= 0).sum())
        if n_c:
            ax.plot([0.5 * pos.min()] * n_c, [0] * n_c, "v", ms=5, mfc="none",
                    color="C3", clip_on=False, zorder=6)
        ax.set_xscale("log")
        ax.set_yticks([])
        ax.tick_params(labelsize=6)
        ax.set_title(
            f"{row['observable'][:42]}\n"
            f"n={len(v)}{f' ({n_zero} cens)' if n_zero else ''}  ·  "
            f"best={best}  ·  ΔAIC={gap:.1f}",
            fontsize=7,
        )
        for name, f in fits.items():
            records.append({"observable": row["observable"], "family": name,
                            "aic": f["aic"], "best": name == best, "gap": gap})

    handles, labels = [], []
    for name, c in COLORS.items():
        handles.append(plt.Line2D([], [], color=c, lw=1.6))
        labels.append(name)
    fig.legend(handles, labels, loc="lower center", ncol=4, frameon=False, fontsize=9)
    fig.suptitle(
        "Candidate family fits per real target  ·  dots = patients  ·  "
        "ΔAIC = gap to 2nd-best (<2 means indistinguishable)",
        fontsize=11, y=0.998,
    )
    fig.tight_layout(rect=(0, 0.022, 1, 0.985))
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.out, dpi=130)
    print(f"wrote {args.out}")

    rec = pd.DataFrame(records)
    print("\n== per-family aggregate ==")
    agg = (
        rec.groupby("family")
        .agg(wins=("best", "sum"), n_rows=("best", "size"), total_aic=("aic", "sum"))
        .sort_values("total_aic")
    )
    print(agg.to_string())

    # Only rows where every family was admissible give a fair head-to-head.
    counts = rec.groupby("observable").size()
    full = counts[counts == counts.max()].index
    sub = rec[rec.observable.isin(full)]
    print(f"\n== head-to-head on the {len(full)} rows with all "
          f"{counts.max()} families admissible ==")
    print(sub.groupby("family").agg(wins=("best", "sum"),
                                    total_aic=("aic", "sum")).sort_values("total_aic").to_string())

    gaps = rec.drop_duplicates("observable")["gap"].dropna()
    print(f"\nΔAIC to 2nd-best: median {gaps.median():.2f}, "
          f"{int((gaps < 2).sum())}/{len(gaps)} rows below 2 (indistinguishable)")


if __name__ == "__main__":
    main()
