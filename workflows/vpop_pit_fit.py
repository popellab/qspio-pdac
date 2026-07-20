# %% [markdown]
# Fitting the VPop by scoring simulated patients through the target CDFs
# =====================================================================
#
# The idea, plainly: for each simulated patient, ask *where on the target
# distribution does this patient sit?* If the model matches the target, those
# scores are spread evenly over (0, 1). How they bunch up says how it is wrong:
#
#     all near 0    -> model's patients are all too low
#     all near 1    -> all too high
#     in the middle -> spread too narrow
#     both ends     -> spread too wide
#     lopsided      -> shape is wrong
#
# So the summary per observable is a few quantiles of those scores, and a
# perfect match is exactly the p-grid itself. Two numbers per observable
# (median + IQR) can only see centre and spread; this sees shape too, and every
# observable lands on the same 0-1 scale regardless of its units.
#
# This became possible only once every target had a fitted parametric family --
# to ask "where on the target does this patient sit" you need the whole target
# distribution, not its median and IQR.
#
# Run cell-by-cell in ipython. Nothing here writes to the repo.

# %%
import numpy as np
import pandas as pd
from scipy import stats

from workflows.run_config import DEFAULT_SCENARIOS as SCENARIOS
from workflows.make_marginal_targets import _observed_targets
from workflows.run_vpop import load_cloud, select_observables, DEFAULT_CLASSIFIER

FITS_CSV = "calibration_targets/vpop_marginal_fits.csv"

# Quantiles of the per-patient scores that form the summary. A perfect match
# returns exactly this vector. Cap by the target's real n -- with n patients you
# get n scores, so asking for more is interpolating points you already have.
P_GRID = np.array([0.10, 0.25, 0.50, 0.75, 0.90])

RESTRICTION_THRESHOLD = 0.5

# %% [markdown]
# ## 1. Target CDFs
# Two sources, and the distinction matters. The 21 `real` rows get their FITTED
# family (beta for bounded `_pct_` fractions, lognormal for `_fc_` ratios) --
# NOT their samples, which are 6-16 patient values tiled to 10k, so an empirical
# CDF off them has only 6-16 steps and every score snaps to a multiple of 1/n.
# The 28 `synthesized` rows have 100k+ Monte Carlo draws, so an empirical CDF is
# smooth and there is no fitted-parameter row to read.

# %%
_EPS = 1e-6  # keep scores strictly inside (0,1) so a later logit cannot blow up


def _fitted_cdf(row):
    """Frozen CDF for a `real` row, from its fitted family."""
    if row["family"] == "beta":
        d = stats.beta(row["a"], row["b"], loc=0.0, scale=1.0)
    elif row["family"] == "lognormal":
        d = stats.lognorm(row["shape"], loc=0.0, scale=row["scale"])
    else:
        raise ValueError(f"unexpected family {row['family']!r} for {row['observable']}")
    return lambda x, d=d: d.cdf(x)


def _empirical_cdf(samples):
    """Step CDF from a `synthesized` row's Monte Carlo draws.

    Fine here because those rows carry 1e5-1e6 draws. Would NOT be fine for a
    real row: its 'samples' are 6-16 patient values tiled to 10k, so the steps
    are the patients and every score would snap to a multiple of 1/n.
    """
    s = np.sort(np.asarray(samples, float))
    s = s[np.isfinite(s)]
    n = len(s)
    return lambda x, s=s, n=n: np.searchsorted(s, x, side="right") / n


def build_target_cdfs(fits_csv=FITS_CSV):
    """{scenario/observable -> cdf(x)} for all 49 targets, plus the fits frame.

    Keyed to match `select_observables`, which names observables
    ``f"{scenario}/{test_statistic_id}"``.
    """
    fits = pd.read_csv(fits_csv)
    _, observed, n_obs = _observed_targets(list(SCENARIOS))

    cdfs, meta = {}, []
    for _, row in fits.iterrows():
        key = f"{row['scenario']}/{row['observable']}"
        if row["kind"] == "real":
            cdfs[key] = _fitted_cdf(row)
            src = f"fitted {row['family']}"
        else:
            cdfs[key] = _empirical_cdf(observed[key])
            src = f"empirical ({len(observed[key]):,} draws)"
        meta.append({"key": key, "kind": row["kind"], "family": row["family"],
                     "n_published": n_obs.get(key), "cdf_source": src})
    return cdfs, pd.DataFrame(meta)


cdfs, cdf_meta = build_target_cdfs()
print(f"{len(cdfs)} target CDFs  "
      f"({(cdf_meta.kind == 'real').sum()} fitted, {(cdf_meta.kind == 'synthesized').sum()} empirical)")

# %% [markdown]
# ### Self-check: score each target against ITSELF
# Push a target's own observed values back through its own CDF. The scores must
# come out ~uniform on (0,1) -- that is what "the CDF describes this data" means.
# For a `real` row this reads on fit quality (6-16 patients, so expect noise);
# for a `synthesized` row it is near-exact by construction (the samples ARE
# draws from that CDF), so it only verifies wiring.
#
# `mean_u` alone is NOT a uniformity check -- any distribution symmetric about
# 0.5 has mean 0.5, including all mass at 0.5 (spread far too narrow) and mass
# split between 0 and 1 (far too wide). It detects location shift and nothing
# else. `var_ratio` = var(u)/(1/12) is the spread companion: <1 too narrow, >1
# too wide. On this self-check they happen to agree (var_ratio spans 0.71-1.24,
# no row passes on mean while failing on spread), but that is a fact about
# comparing a fit to its own data, not a property of the statistic. Scoring the
# MODEL's cloud is where it matters: the prior predictive spans 58.5x against an
# observed 22x, so a correctly centred but over-dispersed cloud gives mean_u
# ~0.5 and var_ratio well above 1. The fitting objective below avoids the issue
# entirely by using the full p-grid, which sees centre, spread and shape.

# %%
_, observed_all, _ = _observed_targets(list(SCENARIOS))

rows = []
for _, m in cdf_meta.iterrows():
    a = np.asarray(observed_all[m["key"]], float)
    a = a[np.isfinite(a)]
    vals = np.unique(a) if m["kind"] == "real" else a   # real rows are tiled
    u = np.clip(cdfs[m["key"]](vals), _EPS, 1 - _EPS)
    rows.append({"key": m["key"], "kind": m["kind"], "n": len(vals),
                 "mean_u": u.mean(), "var_ratio": u.var() / (1 / 12),
                 "ks": stats.kstest(u, "uniform").statistic})

self_check = pd.DataFrame(rows).sort_values("ks", ascending=False)
print("\nWorst self-consistency (uniform => mean_u 0.5, var_ratio 1.0, ks small):")
print(self_check.head(8).to_string(index=False))
for k in ("real", "synthesized"):
    s = self_check[self_check.kind == k]
    print(f"{k:12s}: mean|mean_u-0.5| = {(s.mean_u - 0.5).abs().mean():.3f}   "
          f"mean|var_ratio-1| = {(s.var_ratio - 1).abs().mean():.3f}")

# %% [markdown]
# ## 2. Load the cloud and score every patient
# `u_i = F_target_i(x_i)` per observable. Done ONCE -- the scores never change
# as the proposal moves, which is what makes the loop cheap.

# %%

# %% [markdown]
# ## 3. Summarise and score the fit
# Weighted quantiles of the scores vs the p-grid. With uniform weights this is
# the current prior's fit -- a real diagnostic before any optimisation, and the
# baseline any proposal has to beat.

# %%

# %% [markdown]
# ## 4. Propose (mu, omega) and re-weight
# No re-simulation: reweight the patients already in the cloud by
# `log w = logpdf_proposal(log theta) - logpdf_prior(log theta)`. Needs the
# prior's log-DENSITY, not just draws from it -- check whether the composite
# prior exposes `logpdf`; if not, fitting an MVN to the cloud's log-theta makes
# both sides analytic (an approximation, so treat early numbers as directional).
#
# Report ESS = 1/sum(w^2) beside the loss every iteration. As the proposal moves
# away from the prior the weights concentrate, and the loss becomes meaningless
# before it becomes obviously wrong. ESS in the low hundreds means "this needs
# fresh simulations", not "this is the optimum".

# %%
