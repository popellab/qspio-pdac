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
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from workflows.run_config import DEFAULT_SCENARIOS as SCENARIOS
from workflows.make_marginal_targets import _observed_targets
from workflows.run_vpop import load_cloud

FITS_CSV = "calibration_targets/vpop_marginal_fits.csv"

# Probabilities at which the per-patient scores are summarised. A perfect match
# returns exactly this vector (a uniform's p-th quantile is p). Resolution is
# capped by how well the TARGET is known, not by the 34k-patient cloud: the
# median target is ~10 real patients, so ~1 grid point per patient (9) is as fine
# as the data resolves. Measured: 9 points closes most of the gap to the
# converged loss and leaves the worst-observable ranking unchanged (Kendall tau
# 0.94-1.0 from 5 up to 99 points); going finer just discriminates decile
# features an n=10 target cannot support, and adds collinear constraints in the
# section-4 fit. Kept symmetric so the loss is not biased toward either tail.
P_GRID = np.linspace(0.10, 0.90, 9)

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
import os as _os
from workflows.emulator import newest_pool_hash as _newest_pool_hash
from workflows.run_vpop import MODEL_VERSION as _MODEL_VERSION
_ANCHOR = _os.environ.get("VPOP_ANCHOR") or _newest_pool_hash("baseline_no_treatment", _MODEL_VERSION)
print(f"[vpop_pit_fit] anchor θ-hash: {_ANCHOR}"
      f"{'  (from $VPOP_ANCHOR)' if _os.environ.get('VPOP_ANCHOR') else '  (freshest by mtime)'}")
theta, param_names, obs_frames = load_cloud(list(SCENARIOS), anchor_theta_hash=_ANCHOR)

# The 49 observables ARE the keys of `cdfs` (built in section 1, already filtered
# of cross and center_only targets). Each key is "scenario/target_id", and the
# pool stores that column as `ts:target_id` -- so the simulated cloud is a direct
# lookup, no target-loading or bootstrap needed. sim_obs[:, k] and obs_names[k]
# line up with the CDF for obs_names[k].
obs_names = list(cdfs)
sim_obs = np.column_stack([
    obs_frames[name.split("/")[0]][f"ts:{name.split('/', 1)[1]}"].to_numpy()
    for name in obs_names
])

# A failed sim is not a patient. A NaN here means the ODE didn't integrate for
# that theta (or a statistic was undefined), so drop any draw with a non-finite
# observable. No restriction classifier: that is a surrogate for exactly this
# NaN check, needed only at simulation time when the outputs don't exist yet --
# here we have them, so we check finiteness directly.
keep = np.isfinite(sim_obs).all(axis=1)
theta_c, sim_c = theta[keep], sim_obs[keep]
print(f"{len(theta)} sims  ->  {keep.sum()} usable patients (all observables finite)")

# The single pass that makes the loop cheap: push each plausible patient through
# each observable's target CDF. These scores depend only on the cloud and the
# targets -- neither of which the proposal moves -- so they are computed once and
# never again.
U = np.empty_like(sim_c)
for k, name in enumerate(obs_names):
    U[:, k] = cdfs[name](sim_c[:, k])
U = np.clip(U, _EPS, 1 - _EPS)
print(f"scored U: {U.shape}  (usable patients x observables)")

# %% [markdown]
# ## 3. Summarise and score the fit
# Weighted quantiles of the scores vs the p-grid. With uniform weights this is
# the current prior's fit -- a real diagnostic before any optimisation, and the
# baseline any proposal has to beat.
#
# The summary per observable is the p-grid quantiles of its scores. A perfect
# match returns the p-grid itself, so the residual `q - p_grid` is the whole
# story and its sign pattern says how it is wrong:
#
#     all negative  -> model too low      all positive  -> too high
#     steeper than the line (pinched to 0.5) -> too narrow    flatter -> too wide
#
# `loc = mean_u - 0.5` and `var_ratio = var(u)/(1/12)` are the same two reads as
# scalars; `rms` of the residual is the single number the proposal minimises.

# %%


def weighted_quantiles(u, w, ps=P_GRID):
    """Quantiles of `u` at probabilities `ps` under sample weights `w`.

    Hazen-style plotting positions (cumulative weight minus half the point's own
    weight) so uniform weights reproduce the ordinary quantile and a single
    heavy patient cannot sit exactly at 0 or 1.
    """
    order = np.argsort(u)
    u_s, w_s = u[order], w[order]
    cw = (np.cumsum(w_s) - 0.5 * w_s) / w_s.sum()
    return np.interp(ps, cw, u_s)


def pit_table(U, w, names, p_grid=P_GRID):
    """Per-observable fit: p-grid residual, location, spread, and a scalar rms."""
    rows = []
    for k, name in enumerate(names):
        u = U[:, k]
        q = weighted_quantiles(u, w, p_grid)
        resid = q - p_grid
        mu = float(np.average(u, weights=w))
        var = float(np.average((u - mu) ** 2, weights=w))
        rows.append({
            "observable": name.split("/")[-1],
            "scenario": name.split("/")[0].split("_")[0],
            "loc": mu - 0.5,
            "var_ratio": var / (1 / 12),
            **{f"r{int(100 * p):02d}": r for p, r in zip(p_grid, resid)},
            "rms": float(np.sqrt(np.mean(resid ** 2))),
        })
    df = pd.DataFrame(rows).sort_values("rms", ascending=False).reset_index(drop=True)
    return df


def pit_loss(U, w, names, p_grid=P_GRID):
    """One scalar the proposal minimises: mean squared p-grid residual over all
    observables. Zero = every marginal matched at every grid point."""
    return float(np.mean([
        np.mean((weighted_quantiles(U[:, k], w, p_grid) - p_grid) ** 2)
        for k in range(len(names))
    ]))


# Baseline: uniform weights = the current prior predictive, untilted.
w0 = np.full(len(U), 1.0 / len(U))
base = pit_table(U, w0, obs_names)
print(f"\nBaseline (uniform weights) loss = {pit_loss(U, w0, obs_names):.5f}   "
      f"(0 = perfect; loc>0 too high, var_ratio>1 too wide)\n")
with pd.option_context("display.width", 200, "display.max_rows", 60,
                       "display.float_format", lambda v: f"{v:+.3f}"):
    print(base.to_string(index=False))

# %% [markdown]
# ## 4. Propose (mu, omega) and re-weight
# You never re-simulate. The 34173 patients are fixed; the only move is deciding
# how much each one COUNTS. A weight per patient, chosen so the weighted marginals
# match the targets.
#
# The weight is `q(theta)/p(theta)` -- the cloud was born from the prior `p`, so
# to make it represent a population `q` you up-weight the patients `q` likes more
# than `p` did. `q` is the copula-preserving proposal: the prior's fixed
# correlation `R` (the 45 submodel-coupled pairs) kept, and only the marginal
# `(mu_j, omega_j)` moved -- data speaks to marginals, mechanism owns the joint.
# Because the prior is MVN in log-theta (every marginal Gaussian-in-log), both
# `q` and `p` are analytic and the weight is one matmul with a fixed `R_inv`.
#
# Watch ESS = 1/sum(w^2) beside the loss every step. It is how many patients the
# weighting really leans on: starts at N (uniform), falls as the proposal pulls
# from the prior. Loss -> 0 with ESS still in the thousands means the cloud CAN
# reproduce the data by reweighting (a centering fix, no new sims). Loss stalling
# while ESS collapses means the patients you need are not in the bag -- a real
# structural miss that needs fresh sims, not a better weighting.

# %%
import torch

from workflows.run_config import RunConfig
from workflows.simulator_factory import build_prior

# The prior in log-theta: MVN(m0, D0 R D0), D0 = diag(omega0). `R` is fixed and
# owns the parameter dependence; we move only (mu, omega).
_prior = build_prior(RunConfig()).prior_log
assert list(_prior._param_names) == param_names, "cloud/prior param order mismatch"

m0 = np.array([mg.mean() for mg in _prior._marginals])   # prior marginal centers (log)
omega0 = np.array([mg.std() for mg in _prior._marginals])  # prior marginal scales (log)
R_inv = np.asarray(_prior._R_inv, dtype=np.float64)        # (P, P), fixed

# log-theta for the usable cloud, aligned to prior order (verified identical).
logth = np.log(np.clip(theta_c, 1e-300, None))             # (N, P)

# Denominator log p(theta_i): fixed per patient, so computed ONCE.
logp_fixed = _prior.log_prob(torch.tensor(logth, dtype=torch.float32)).numpy()


def log_proposal(mu, omega):
    """log q(theta_i) for MVN(mu, diag(omega) R diag(omega)), up to a constant
    that cancels in the weight normalisation. `s` is the standardised residual;
    `s @ R_inv` is a single BLAS matmul."""
    s = (logth - mu) / omega                       # (N, P)
    quad = -0.5 * np.einsum("np,np->n", s @ R_inv, s)
    return quad - np.log(omega).sum()              # -sum log omega_j (const in i)


def weights(mu, omega):
    """Importance weights: how much each cloud patient counts under q vs p."""
    logw = log_proposal(mu, omega) - logp_fixed
    logw -= logw.max()                             # stabilise before exp
    w = np.exp(logw)
    return w / w.sum()


def ess(w):
    """Effective sample size: how many patients the weighting leans on. N at the
    anchor (uniform), falling as the proposal pulls away from the prior."""
    return 1.0 / np.sum(w ** 2)


# Anchor: at the prior's own marginals q == p, so weights are uniform and the fit
# is exactly the section-3 baseline. If this is not ESS==N and loss==0.084, the
# wiring is wrong -- fix it before optimising anything.
w_anchor = weights(m0, omega0)
print(f"anchor  ESS = {ess(w_anchor):8.1f} / {len(w_anchor)}   "
      f"pit_loss = {pit_loss(U, w_anchor, obs_names):.5f}   (expect uniform, 0.08397)")

# %% [markdown]
# ### Differentiable twin (torch), for gradient-based optimisation
# The sort in the weighted quantile is NOT an obstacle: the scores `U` are fixed
# data, so their sort order is a constant permutation -- computed once. Everything
# downstream of `(mu, omega)` is then smooth (softmax weights -> plotting-position
# `cw` -> linear interp), so autograd gives a clean gradient. This buys the ONE
# thing gradient-free methods can't: optimising all 271 params at once under a
# ridge, with the ~256 unidentifiable directions taking near-zero gradient and
# the ridge pinning them at the anchor -- no hand-picked moving set.
#
# Shares `logp_fixed` with the numpy path, so `pit_loss_t` matches `pit_loss` to
# float precision. Verified below at the anchor and a random proposal.

# %%
_DT = torch.float64
_logth_t = torch.tensor(logth, dtype=_DT)                 # (N, P)  constant
_Rinv_t = torch.tensor(R_inv, dtype=_DT)                  # (P, P)  constant
_logp_t = torch.tensor(logp_fixed, dtype=_DT)             # (N,)    constant (shared)
_m0_t = torch.tensor(m0, dtype=_DT)                       # (P,)
_omega0_t = torch.tensor(omega0, dtype=_DT)               # (P,)
_U_t = torch.tensor(U, dtype=_DT)                         # (N, K)  constant
_pgrid_t = torch.tensor(P_GRID, dtype=_DT)                # (G,)
_P = _logth_t.shape[1]

# For the KL(q||p) penalty: q and p are both MVN in log-theta sharing R, so KL is
# closed form. `_M = R_inv ∘ R` (Hadamard) is the only extra constant it needs.
_R_t = torch.tensor(np.asarray(_prior._R), dtype=_DT)     # (P, P)  prior correlation
_M_t = _Rinv_t * _R_t                                     # (P, P)  R_inv ∘ R

# Sort each observable's scores ONCE -- the permutation never changes because U
# is data, not a function of (mu, omega). `_sort_idx` reorders any weight vector
# into each column's ascending-score order.
_sort_idx = torch.argsort(_U_t, dim=0)                    # (N, K)
_U_sorted_T = torch.gather(_U_t, 0, _sort_idx).T.contiguous()  # (K, N)


def weights_t(mu, omega):
    """Torch twin of `weights`: softmax(log q - log p) with fixed R_inv."""
    s = (_logth_t - mu) / omega                           # (N, P)
    quad = -0.5 * ((s @ _Rinv_t) * s).sum(1)              # (N,)
    logw = (quad - torch.log(omega).sum()) - _logp_t
    return torch.softmax(logw, dim=0)


def _wquantiles_t(w):
    """Weighted p-grid quantiles per observable -> (K, G). Plotting-position `cw`
    then batched linear interp; flat outside the range, matching np.interp."""
    w_sorted = w[_sort_idx]                               # (N, K)
    cw = (torch.cumsum(w_sorted, 0) - 0.5 * w_sorted) / w_sorted.sum(0, keepdim=True)
    cw_T = cw.T.contiguous()                              # (K, N)
    K, N = cw_T.shape
    q = _pgrid_t.unsqueeze(0).expand(K, -1).contiguous()  # (K, G)
    hi = torch.searchsorted(cw_T, q).clamp(1, N - 1)      # constant indices (a.e.)
    lo = hi - 1
    cw_lo, cw_hi = torch.gather(cw_T, 1, lo), torch.gather(cw_T, 1, hi)
    u_lo, u_hi = torch.gather(_U_sorted_T, 1, lo), torch.gather(_U_sorted_T, 1, hi)
    t = ((q - cw_lo) / (cw_hi - cw_lo).clamp_min(1e-12)).clamp(0, 1)
    return u_lo + t * (u_hi - u_lo)                       # (K, G)


def pit_loss_t(w):
    """Torch twin of `pit_loss`: mean squared p-grid residual over observables."""
    return (_wquantiles_t(w) - _pgrid_t.unsqueeze(0)).pow(2).mean()


def ess_t(w):
    return 1.0 / (w ** 2).sum()


def kl_qp(shift, lscale):
    """KL(q||p) for the copula-preserving proposal. Both q and p are MVN in
    log-theta sharing R, so KL collapses to a closed form in the standardised
    coords: a scale term rᵀMr, a mean term shiftᵀR⁻¹shift, and a log-det term.
    Zero at the anchor (shift=0, lscale=0 -> r=1, rᵀMr = tr(R⁻¹R) = P).

    This is the ESS-cost geometry: penalising by KL charges a move by how much
    weight variance it induces, so pulling a rho~1 pair apart (huge R⁻¹) is
    expensive and the optimiser stays on the prior's ridges instead of spending
    ESS to decorrelate parameters the prior legitimately ties together."""
    r = torch.exp(lscale)
    tr_term = r @ (_M_t @ r)
    mean_term = shift @ (_Rinv_t @ shift)
    return 0.5 * (tr_term + mean_term - _P - 2.0 * lscale.sum())


def make_objective(moving, lam=1e-2):
    """Scalar objective in STANDARDISED coords for the optimiser. `x` is a length
    -2*len(moving) vector: [shift..., lscale...], zero == anchor. shift_j moves
    mu_j by shift_j prior-sigmas; lscale_j scales omega_j by exp(lscale_j). Frozen
    params stay at the anchor.

    Penalty is `lam * KL(q||p)`, NOT an isotropic ridge: KL charges each direction
    by its true ESS cost (via R⁻¹), so the optimiser cannot cheaply wander into the
    stiff correlated directions that collapse ESS. `lam` is the loss<->ESS dial --
    SWEEP it. Returns a callable `f(x)->scalar tensor`; call `.backward()`."""
    mv = torch.as_tensor(moving, dtype=torch.long)
    n = len(mv)

    def f(x):
        shift = torch.zeros(_P, dtype=_DT).scatter(0, mv, x[:n])
        lscale = torch.zeros(_P, dtype=_DT).scatter(0, mv, x[n:])
        mu = _m0_t + shift * _omega0_t
        omega = _omega0_t * torch.exp(lscale)
        return pit_loss_t(weights_t(mu, omega)) + lam * kl_qp(shift, lscale)

    return f, n


# Verify the twin: anchor matches the baseline, and a random proposal matches the
# numpy path to float precision (shared denominator, same quantile rule).
with torch.no_grad():
    w0_t = weights_t(_m0_t, _omega0_t)
    print(f"torch anchor  ESS = {ess_t(w0_t):8.1f}   pit_loss_t = {pit_loss_t(w0_t):.5f}")
    _rng = np.random.default_rng(0)
    _mu_r = m0 + 0.3 * omega0 * _rng.standard_normal(_P)
    _om_r = omega0 * np.exp(0.2 * _rng.standard_normal(_P))
    _wn = weights(_mu_r, _om_r)
    _wt = weights_t(torch.tensor(_mu_r), torch.tensor(_om_r))
    print(f"random proposal  |pit_loss_t - pit_loss| = "
          f"{abs(float(pit_loss_t(_wt)) - pit_loss(U, _wn, obs_names)):.2e}   "
          f"|ESS_t - ESS| = {abs(float(ess_t(_wt)) - ess(_wn)):.2e}")

# Gradient smoke-test: one backward pass gives finite grads on the standardised
# coords -- this is also the anchor sensitivity map (which param shift most moves
# the loss) when evaluated at x=0.
_f, _n = make_objective(moving=list(range(_P)), lam=0.0)
_x = torch.zeros(2 * _n, dtype=_DT, requires_grad=True)
_f(_x).backward()
_g = _x.grad[:_n].numpy()
_top = np.argsort(-np.abs(_g))[:6]
print("anchor sensitivity d(loss)/d(shift), top movers:")
for j in _top:
    print(f"   {param_names[j]:22s}  grad = {_g[j]:+.4e}")

# %% [markdown]
# ### Watch the marginals move
# The model's marginal for observable k is just the WEIGHTED distribution of the
# cloud's simulated values `sim_c[:, k]` -- nothing is pushed through a simulator,
# each patient's observable is fixed and only its weight changes. So
# `plot_marginals(w)` overlays, per observable, the fixed TARGET (grey fill) and
# the model marginal under weights `w` (red line). Call it at the anchor, then at
# any proposal `weights(mu, omega)`, to see the red curves slide toward grey.
# Everything is drawn in log10(value) so a fold-change and a density share an axis.

# %%
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def _target_samples(n=40000, seed=0):
    """Draws standing in for each target marginal: the fitted family for `real`
    rows (so the curve is smooth, not 6-16 tiled points), the Monte-Carlo draws
    already carried by `synthesized` rows."""
    rng = np.random.default_rng(seed)
    fits = pd.read_csv(FITS_CSV)
    out = {}
    for _, r in fits.iterrows():
        key = f"{r['scenario']}/{r['observable']}"
        if r["kind"] != "real":
            out[key] = np.asarray(observed_all[key], float)
        elif r["family"] == "beta":
            out[key] = stats.beta(r["a"], r["b"], 0.0, 1.0).rvs(n, random_state=rng)
        else:
            out[key] = stats.lognorm(r["shape"], 0.0, r["scale"]).rvs(n, random_state=rng)
    return out


_tgt_samples = _target_samples()


def plot_marginals(w, path="figures/vpop_marginals_current.png", ncol=7):
    """Target (grey) vs weighted-cloud model marginal (red) for all 49 observables."""
    nrow = int(np.ceil(len(obs_names) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.0 * ncol, 2.1 * nrow))
    axes = np.atleast_1d(axes).ravel()
    for ax in axes[len(obs_names):]:
        ax.set_visible(False)

    for k, (ax, key) in enumerate(zip(axes, obs_names)):
        tgt = _tgt_samples[key]
        tgt = tgt[tgt > 0]
        mod = sim_c[:, k]
        pos = mod > 0
        Lt, Lm, wm = np.log10(tgt), np.log10(mod[pos]), w[pos]
        lo = min(np.percentile(Lt, 0.5), np.percentile(Lm, 0.5))
        hi = max(np.percentile(Lt, 99.5), np.percentile(Lm, 99.5))
        edges = np.linspace(lo, hi, 40)
        ax.hist(Lt, bins=edges, density=True, color="0.55", alpha=0.40)
        ax.hist(Lm, bins=edges, density=True, weights=wm, histtype="step",
                color="C3", lw=1.5)

        # tie the picture to the number the loss sees for this observable.
        resid = weighted_quantiles(U[:, k], w, P_GRID) - P_GRID
        ax.set_title(f"{key.split('/')[-1][:30]}\nrms={np.sqrt((resid**2).mean()):.3f}"
                     f"  loc={np.average(U[:, k], weights=w) - 0.5:+.2f}", fontsize=6.5)
        ax.set_yticks([])
        ax.tick_params(labelsize=5)
    fig.suptitle("grey = target marginal    red = model marginal (weighted cloud)    "
                 "x = log10(value)", fontsize=10, y=0.999)
    fig.tight_layout(rect=(0, 0, 1, 0.985))
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=110)
    plt.close(fig)
    print(f"wrote {path}  (loss {pit_loss(U, w, obs_names):.4f}, ESS {ess(w):.0f})")


# The anchor picture: uniform weights = the prior predictive, the starting point
# every proposal has to improve on.
plot_marginals(w_anchor, "figures/vpop_marginals_anchor.png")

# %% [markdown]
# ### The optimisation (yours to write)
# Two ways to propose `(mu, omega)`, both on top of the primitives above:
#
#   - Gradient-free, small hand-picked set: `scipy.optimize.minimize(obj, x0,
#     method="Powell")` where `obj(x)` wraps `make_objective` (numpy in/out). Fine
#     up to ~30 params; no torch needed.
#   - Gradient-based, all 271 under a ridge: `make_objective(range(P), lam)` +
#     `torch.optim.LBFGS` (or Adam). The ridge keeps ESS alive AND pins the
#     unidentifiable directions; sweep `lam` and read the loss/ESS trade-off.
#
# Whichever: report `pit_loss` and `ess` together every step, and stop when ESS
# hits a floor (a few thousand), NOT when the loss looks lowest -- past the floor
# the loss is a few heavily-weighted patients and means nothing.

# %%
