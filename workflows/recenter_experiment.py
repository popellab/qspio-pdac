# %% [markdown]
# One-iteration re-centering experiment
# =====================================
#
# The question this answers: **is the CD8/Treg/CD4 joint miss a *centering*
# problem the composed prior can be shifted out of, or a *structural* wall
# (e.g. the k_CD8_T_pro Ki67 cap) that a shift cannot cross?**
#
# The move is one frozen ABC-SMC step (see
# `notes/calibration/abc_smc_closed_loop_design.md`):
#
#   1. Load the current-main baseline cloud (the freshest θ-matched pool).
#   2. Score each cloud draw as "jointly good" = CD8 **and** CD4 **and** Treg
#      density all within [0.5, 2]× their observed medians. On main this is
#      ~0.3 % of draws (the coherent corner is tiny and diffuse).
#   3. Read the coherent-corner **shift** off that corner:
#      `delta = log-median(good draws) − log-median(all draws)`, per parameter.
#   4. Re-center the composed prior's proposal by `delta` on the most-shifted
#      params (copula structure + marginal σ preserved), draw N, restriction-
#      filter, and simulate **baseline only** on HPC.
#   5. Verdict: does the jointly-good fraction jump (re-centering works → worth
#      automating the loop) or stall (structural → do mechanism work first)?
#
# Run it cell-by-cell in ipython (`%run -i workflows/recenter_experiment.py` up
# to a `# %%` marker, or paste cells). Each cell prints what it found so you can
# stop and poke at the intermediate objects. Nothing here writes to the repo
# except the optional final save cell.
#
# NOTE: the composed prior may be flagged STALE (k_CD8_death / CXCL12_50_Texcl
# fingerprints drifted). That is pre-existing and only a warning — it does not
# invalidate the experiment, but if you want the shift computed against a
# freshly-regenerated prior, run `scripts/regen_submodel_priors.py` first.

# %%
import re
import numpy as np
import pandas as pd

from workflows.run_config import RunConfig
from workflows.simulator_factory import build_fused_stack
from workflows.emulator import _pool_parquets, _mtime, scenario_observable_map
from workflows.hierarchical_runner import _build_accept_fn

# ---- experiment configuration ----------------------------------------------
SCENARIO = "baseline_no_treatment"          # simulate this scenario only
JOINT_OBS = {                                # role -> calibration_target id
    "cd8":  "cd8_density_baseline_pooled",
    "cd4":  "cd4_helper_density",
    "treg": "treg_density_baseline",
}
BAND = (0.5, 2.0)                            # "good" = obs/median within this band
N_PROPOSE = 2000                            # shifted draws to simulate on HPC
N_ACTIVE = 8                                # shift the top-N most-shifted params
ACTIVE_PARAMS = None                        # or a list[str] to override N_ACTIVE
POOL_SUFFIX = "recenter_experiment"         # HPC pool suffix for the new sims
SEED = 12345

cfg = RunConfig()
# Baseline-only stack: one CppSimulator → live table columns are named ts:<id>,
# which makes the joint-observable parse trivial (no ts:<index> resolver needed).
cfg.scenarios = {SCENARIO: RunConfig().scenarios[SCENARIO]}
print(f"Scenario   : {SCENARIO}")
print(f"Joint obs  : {JOINT_OBS}")
print(f"Band       : obs/median ∈ [{BAND[0]}, {BAND[1]}]")

# %% [markdown]
# ## 1. Build the fused stack (composed prior + baseline sim + MSR)
# This is the refactored-out `simulator_factory.build_fused_stack` — the exact
# same prior + CppSimulator wiring `sbi_runner` uses, so the shift is applied to
# the operating-point prior, not the raw CSV defaults.

# %%
stack = build_fused_stack(cfg)
prior = stack.prior.prior_log
param_names = list(stack.prior.param_names)
sim = stack.sims[SCENARIO]
msr = stack.msr
P = len(param_names)
print(f"Prior params: {P}")
print(f"Composed prior effective submodel yaml: {stack.prior.submodel_priors_yaml}")

# Observed medians for the joint observables, straight from the sim's derived
# test-stats CSV (guaranteed consistent with the live ts:<id> columns).
_ts = pd.read_csv(sim.test_stats_csv).set_index("test_statistic_id")
OBS_MEDIAN = {role: float(_ts.loc[tid, "median"]) for role, tid in JOINT_OBS.items()}
print("Observed medians:")
for role, tid in JOINT_OBS.items():
    print(f"  {role:5s} {tid:34s} median = {OBS_MEDIAN[role]:.4g}")

# %% [markdown]
# ## 2. Load the current-main baseline cloud (freshest θ-matched pool)
# Pool parquets store physical θ in `param:<name>` columns and observables in
# positional `ts:<j>` columns. `scenario_observable_map` names the ts columns in
# the fused-derive order so we can pull the three joint observables out.

# %%
pools = _pool_parquets(SCENARIO, cfg.model_version)
if not pools:
    raise SystemExit(
        f"No pools for {SCENARIO} / {cfg.model_version}. Run a baseline SBI/VPop "
        f"pass first (or point cfg.model_version at the right pool family)."
    )
POOL = max(pools, key=_mtime)
cloud = pd.read_parquet(POOL)
print(f"Cloud pool : {POOL}")
print(f"Cloud rows : {len(cloud)}")

pcols = [c for c in cloud.columns if c.startswith("param:")]
pool_pnames = [c[len("param:"):] for c in pcols]
if pool_pnames != param_names:
    # Reindex the pool θ into the prior's param order (they should already match
    # — same CSV — but never trust column order across artifacts).
    print("  NOTE: pool param order != prior order; reindexing.")
    pos = {n: i for i, n in enumerate(pool_pnames)}
    order = [pos[n] for n in param_names]
    theta_cloud = cloud[pcols].to_numpy(float)[:, order]
else:
    theta_cloud = cloud[pcols].to_numpy(float)

# Map the joint observable ids to their positional ts:<j> columns.
omap = scenario_observable_map(SCENARIO, cfg.scenarios[SCENARIO]["calibration_targets"],
                               cfg.cross_scenario_targets or [])
id_to_j = {r["test_statistic_id"]: j for j, r in omap.iterrows()}
obs_cloud = {}
for role, tid in JOINT_OBS.items():
    j = id_to_j[tid]
    obs_cloud[role] = cloud[f"ts:{j}"].to_numpy(float)
    print(f"  {role:5s} → ts:{j}  ({tid})")

# %% [markdown]
# ## 3. Score the cloud: baseline jointly-good fraction
# The number to beat. On current main this should land around ~0.3 %.

# %%
def joint_good_mask(obs_by_role):
    """True where CD8 & CD4 & Treg are all within BAND× their observed median."""
    m = np.ones(len(next(iter(obs_by_role.values()))), dtype=bool)
    for role, vals in obs_by_role.items():
        ratio = vals / OBS_MEDIAN[role]
        m &= np.isfinite(ratio) & (ratio >= BAND[0]) & (ratio <= BAND[1])
    return m

good_cloud = joint_good_mask(obs_cloud)
n_good, n_tot = int(good_cloud.sum()), len(good_cloud)
print(f"Cloud jointly-good: {n_good}/{n_tot} = {n_good / n_tot:.2%}")
# per-observable hit rates for context (which axis is the binding one)
for role, vals in obs_cloud.items():
    r = vals / OBS_MEDIAN[role]
    hit = np.mean(np.isfinite(r) & (r >= BAND[0]) & (r <= BAND[1]))
    print(f"  {role:5s} alone within band: {hit:.1%}   (median ratio {np.nanmedian(r):.2f}×)")

# %% [markdown]
# ## 4. Read the coherent-corner shift off the good draws
# `delta[p] = median(log θ | good) − median(log θ | all)`. Rank by |delta| in
# units of the prior marginal σ (a shift is only "big" relative to how much the
# prior already lets that param move). The active set defaults to the top-N.

# %%
LP_cloud = np.log(np.clip(theta_cloud, 1e-300, None))
delta = np.median(LP_cloud[good_cloud], axis=0) - np.median(LP_cloud, axis=0)

# prior marginal σ (log space) for scaling — dist_param2 in the CSV.
prior_sigma = pd.read_csv(cfg.priors_csv)["dist_param2"].to_numpy(float)
delta_in_sigma = delta / np.where(prior_sigma > 0, prior_sigma, np.nan)

rank = np.argsort(-np.abs(delta_in_sigma))
print(f"Top {max(N_ACTIVE, 12)} shifted params (Δ in log space and in prior-σ):")
print(f"  {'param':32s} {'Δlog':>8s} {'Δ/σ':>7s} {'exp(Δ)':>8s}")
for i in rank[:max(N_ACTIVE, 12)]:
    print(f"  {param_names[i]:32s} {delta[i]:+8.3f} {delta_in_sigma[i]:+7.2f} "
          f"{np.exp(delta[i]):8.3f}×")

if ACTIVE_PARAMS is not None:
    active_idx = np.array([param_names.index(n) for n in ACTIVE_PARAMS])
else:
    active_idx = rank[:N_ACTIVE]
active_names = [param_names[i] for i in active_idx]
print(f"\nActive (shifted) params: {active_names}")
# k_CD8_T_pro crossing its Ki67 cap (~0.08/day) is the structural tell — flag it.
if "k_CD8_T_pro" in active_names:
    i = param_names.index("k_CD8_T_pro")
    shifted_med = np.exp(np.median(LP_cloud[:, i]) + delta[i])
    print(f"  ⚠ k_CD8_T_pro shifts to ~{shifted_med:.3f}/day "
          f"(Ki67 cap ≈ 0.08 — expect it to saturate against the cap).")

# %% [markdown]
# ## 5. Draw the re-centered proposal, restriction-filter
# Sample log-θ from the composed prior (preserves copula correlations + marginal
# σ), add `delta` on the active dims only, exp → physical θ, then drop draws the
# restriction classifier rejects (same viability gate the runner uses).

# %%
rng = np.random.default_rng(SEED)
# copula sample is deterministic on its own torch seed; oversample so we still
# have ≥N_PROPOSE after the restriction filter.
import torch
torch.manual_seed(SEED)
OVERSAMPLE = 3
log_draws = np.asarray(prior.sample((N_PROPOSE * OVERSAMPLE,)), dtype=float)
log_draws[:, active_idx] += delta[active_idx]
theta_prop = np.exp(log_draws)
print(f"Proposed (pre-filter): {theta_prop.shape}")

accept_fn = _build_accept_fn(cfg, param_names)
if accept_fn is not None:
    keep = np.asarray(accept_fn(theta_prop), dtype=bool)
    theta_prop = theta_prop[keep]
    print(f"Restriction filter   : {keep.sum()}/{len(keep)} viable ({keep.mean():.1%})")
theta_prop = theta_prop[:N_PROPOSE]
print(f"Simulating           : {theta_prop.shape[0]} draws")

# %% [markdown]
# ## 6. Simulate baseline on HPC
# Injects arbitrary θ through the fused path. First call bootstraps the remote
# venv + builds qsp_sim on the pinned branch (cfg.cpp_branch); repeat calls hit
# the θ-keyed cache. This blocks until the SLURM array returns.

# %%
per_scen = msr.simulate_with_parameters_all(
    theta_prop, backend="hpc", pool_suffix=POOL_SUFFIX,
)
theta_out, table = per_scen[SCENARIO]
prop = table.to_pandas() if hasattr(table, "to_pandas") else pd.DataFrame(table)
print(f"Returned rows: {len(prop)}")

# %% [markdown]
# ## 7. Verdict
# Jointly-good fraction on the re-centered sims vs the cloud's baseline. A jump
# (≈ ×10–50, into double digits) says re-centering lands in the corner → the
# loop is worth automating. A stall (still low single-digit %) says the corner
# is blocked structurally — likely k_CD8_T_pro against the Ki67 cap — and the
# next move is mechanism work, not proposal shifting.

# %%
obs_prop = {}
for role, tid in JOINT_OBS.items():
    col = f"ts:{tid}"
    if col not in prop.columns:
        raise RuntimeError(f"{col} missing from sim output; columns: "
                           f"{[c for c in prop.columns if c.startswith('ts:')][:8]}…")
    obs_prop[role] = prop[col].to_numpy(float)

good_prop = joint_good_mask(obs_prop)
finite = np.ones(len(good_prop), dtype=bool)
for vals in obs_prop.values():
    finite &= np.isfinite(vals)
n_gp, n_fin = int(good_prop.sum()), int(finite.sum())

print("=" * 64)
print(f"  cloud (main)     jointly-good: {n_good}/{n_tot} = {n_good/n_tot:.2%}")
print(f"  re-centered      jointly-good: {n_gp}/{len(good_prop)} = "
      f"{n_gp/len(good_prop):.2%}  ({n_gp}/{n_fin} of finite)")
print(f"  fold change vs cloud         : "
      f"{(n_gp/len(good_prop)) / max(n_good/n_tot, 1e-9):.1f}×")
print("=" * 64)
for role, vals in obs_prop.items():
    r = vals / OBS_MEDIAN[role]
    hit = np.mean(np.isfinite(r) & (r >= BAND[0]) & (r <= BAND[1]))
    print(f"  {role:5s} within band: {hit:.1%}   (median ratio {np.nanmedian(r):.2f}×)")

# %% [markdown]
# ## 8. (optional) Save the run for later inspection

# %%
def save(out_dir="figures/recenter_experiment"):
    from pathlib import Path
    d = Path(out_dir); d.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"param": param_names, "delta_log": delta,
                  "delta_in_sigma": delta_in_sigma,
                  "active": [n in active_names for n in param_names]}).to_csv(
        d / "shift.csv", index=False)
    prop.to_csv(d / "recentered_baseline_sims.csv", index=False)
    pd.DataFrame({
        "metric": ["cloud_good", "cloud_total", "recentered_good",
                   "recentered_total", "recentered_finite"],
        "value": [n_good, n_tot, n_gp, len(good_prop), n_fin],
    }).to_csv(d / "verdict.csv", index=False)
    print(f"Wrote {d}/shift.csv, recentered_baseline_sims.csv, verdict.csv")

# save()
