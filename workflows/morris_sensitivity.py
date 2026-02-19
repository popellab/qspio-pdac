#!/usr/bin/env python3
"""
Morris Sensitivity Analysis for PDAC QSP Model

Performs Morris (Elementary Effects) screening to identify which of the 175 QSP
model parameters most influence calibration target outputs. This is a pre-SBI
screening step to enable dimensionality reduction.

Morris method outputs per parameter per output:
- mu_star: Mean absolute elementary effect (importance measure)
- sigma: Std of elementary effects (interaction/nonlinearity indicator)
- When sigma >> mu_star, the parameter is involved in interactions or nonlinear effects

Usage:
    python workflows/morris_sensitivity.py

Output:
    figures/morris_sensitivity/   - Bar plots, scatter plots, heatmap
    results/morris_sensitivity/   - CSV rankings and raw results
"""

import json
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from SALib.sample import morris as morris_sampler
from SALib.analyze import morris as morris_analyzer

from qsp_hpc import QSPSimulator

# ============================================================================
# CONFIGURATION
# ============================================================================

PRIORS_CSV = 'scenarios/pdac_priors.csv'
CALIBRATION_TARGETS_DIR = 'calibration_targets'
SCENARIO = 'baseline_no_treatment'
MODEL_SCRIPT = 'immune_oncology_model_PDAC'
MODEL_VERSION = 'morris_screening_v1'
MODEL_DESCRIPTION = 'Morris screening: 175 params, 47 calibration targets, baseline scenario'

N_TRAJECTORIES = 20       # r=20 trajectories -> 20*(175+1) = 3520 sims
NUM_LEVELS = 4            # p=4 levels in the Morris grid
SEED = 2025

# NaN filtering threshold: drop outputs where >50% of sims produce NaN
NAN_THRESHOLD = 0.50

# Restriction estimator: set to path to pre-filter DOE using trained classifier
# Run workflows/restriction_estimator.py first to generate these artifacts
RESTRICTION_ESTIMATOR_DIR = None  # e.g., Path('cache/restriction_estimator')
OVERSAMPLE_FACTOR = 3             # Generate 3x trajectories, filter down to N_TRAJECTORIES

# Visualization
TOP_N_PARAMS = 20         # Show top-N params in bar plots
FIG_DIR = Path('figures/morris_sensitivity')
RESULTS_DIR = Path('results/morris_sensitivity')

# ============================================================================
# 1. Load priors and build SALib problem definition
# ============================================================================
print("=" * 80)
print("MORRIS SENSITIVITY ANALYSIS FOR PDAC QSP MODEL")
print("=" * 80)

print(f"\n1. Loading priors from {PRIORS_CSV}...")
priors_df = pd.read_csv(PRIORS_CSV)
param_names = priors_df['name'].tolist()
n_params = len(param_names)
print(f"   {n_params} parameters loaded")

# All parameters in pdac_priors.csv are lognormal — sample in log10-space
# Bounds: [log10(lower_bound), log10(upper_bound)]
lower_bounds = priors_df['lower_bound'].values
upper_bounds = priors_df['upper_bound'].values
distributions = priors_df['distribution'].values

# Verify all distributions are lognormal (expected for this model)
non_lognormal = [n for n, d in zip(param_names, distributions) if d != 'lognormal']
if non_lognormal:
    print(f"   WARNING: Non-lognormal parameters found: {non_lognormal}")
    print(f"   These will still be sampled in log10-space (assuming positive-valued)")

# Build bounds in log10-space
log10_bounds = []
for i in range(n_params):
    lb = np.log10(lower_bounds[i])
    ub = np.log10(upper_bounds[i])
    log10_bounds.append([lb, ub])

problem = {
    'num_vars': n_params,
    'names': param_names,
    'bounds': log10_bounds,
}
print(f"   SALib problem: {n_params} variables, bounds in log10-space")

# ============================================================================
# 2. Generate Morris DOE matrix (with optional classifier pre-filtering)
# ============================================================================
if RESTRICTION_ESTIMATOR_DIR is not None:
    re_dir = Path(RESTRICTION_ESTIMATOR_DIR)
    n_generate = N_TRAJECTORIES * OVERSAMPLE_FACTOR
    print(f"\n2. Generating Morris DOE with classifier pre-filtering...")
    print(f"   Oversampling: {n_generate} trajectories (x{OVERSAMPLE_FACTOR}), target {N_TRAJECTORIES}")

    # Load restriction estimator artifacts
    print(f"   Loading classifier from {re_dir}/...")
    with open(re_dir / 'restricted_prior.pkl', 'rb') as f:
        restricted_prior = pickle.load(f)
    with open(re_dir / 'metadata.json', 'r') as f:
        re_metadata = json.load(f)
    print(f"   Restriction estimator: NaN rate {re_metadata['nan_rate_unrestricted']:.1%} -> "
          f"{re_metadata['nan_rate_restricted']:.1%}")

    # Extract the accept/reject function from the RestrictedPrior
    accept_reject_fn = restricted_prior._accept_reject_fn

    # Generate oversampled DOE
    X_log10_full = morris_sampler.sample(problem, N=n_generate, num_levels=NUM_LEVELS, seed=SEED)
    traj_size = n_params + 1
    n_generated_trajs = X_log10_full.shape[0] // traj_size
    print(f"   Generated {n_generated_trajs} trajectories ({X_log10_full.shape[0]} points)")

    # Predict validity for all DOE points using the classifier
    theta_full = 10.0 ** X_log10_full  # original space
    theta_tensor = torch.tensor(theta_full, dtype=torch.float32)

    with torch.no_grad():
        predictions = accept_reject_fn(theta_tensor)  # True = valid

    # Filter: keep only trajectories where ALL points are predicted valid
    kept_trajs = []
    for t in range(n_generated_trajs):
        start = t * traj_size
        end = start + traj_size
        if predictions[start:end].all():
            kept_trajs.append(t)

    print(f"   Classifier prediction: {predictions.sum().item()}/{len(predictions)} points valid")
    print(f"   Complete valid trajectories: {len(kept_trajs)}/{n_generated_trajs}")

    if len(kept_trajs) < N_TRAJECTORIES:
        print(f"   WARNING: Only {len(kept_trajs)} valid trajectories (need {N_TRAJECTORIES})")
        print(f"   Using all {len(kept_trajs)} valid trajectories. Consider increasing OVERSAMPLE_FACTOR.")
        selected_trajs = kept_trajs
    else:
        selected_trajs = kept_trajs[:N_TRAJECTORIES]
        print(f"   Selected first {N_TRAJECTORIES} valid trajectories")

    # Rebuild DOE from selected trajectories
    selected_rows = []
    for t in selected_trajs:
        start = t * traj_size
        end = start + traj_size
        selected_rows.extend(range(start, end))

    X_log10 = X_log10_full[selected_rows]
    theta = theta_full[selected_rows]
    n_sims = X_log10.shape[0]
    print(f"   Pre-filtered DOE: {n_sims} simulations ({len(selected_trajs)} trajectories)")

else:
    print(f"\n2. Generating Morris DOE (r={N_TRAJECTORIES}, p={NUM_LEVELS})...")
    X_log10 = morris_sampler.sample(problem, N=N_TRAJECTORIES, num_levels=NUM_LEVELS, seed=SEED)
    n_sims = X_log10.shape[0]
    expected_sims = N_TRAJECTORIES * (n_params + 1)
    print(f"   DOE matrix shape: {X_log10.shape}")
    print(f"   Total simulations: {n_sims} (expected: {expected_sims})")

    # Transform from log10-space to original parameter space
    theta = 10.0 ** X_log10

print(f"   Theta range [{theta.min():.2e}, {theta.max():.2e}]")

# ============================================================================
# 3. Run simulations via QSPSimulator
# ============================================================================
print(f"\n3. Setting up QSPSimulator...")
sim = QSPSimulator(
    priors_csv=PRIORS_CSV,
    calibration_targets=CALIBRATION_TARGETS_DIR,
    model_script=MODEL_SCRIPT,
    model_version=MODEL_VERSION,
    model_description=MODEL_DESCRIPTION,
    scenario=SCENARIO,
    project_root=Path('.').resolve(),
    verbose=True,
)

print(f"\n   Running {n_sims} simulations...")
Y = sim.simulate_with_parameters(theta, pool_suffix='morris_doe')
print(f"   Output matrix shape: {Y.shape}")

# Get target names from the simulator's internal test statistics
target_names = sim._test_stats_df['test_statistic_id'].tolist()
print(f"   {len(target_names)} calibration targets")

# ============================================================================
# 4. Filter outputs with high NaN rates
# ============================================================================
print(f"\n4. Filtering NaN outputs (threshold: {NAN_THRESHOLD * 100:.0f}%)...")

nan_rates = np.isnan(Y).mean(axis=0)
kept_cols = np.where(nan_rates <= NAN_THRESHOLD)[0]
dropped_cols = np.where(nan_rates > NAN_THRESHOLD)[0]

print(f"   Kept:    {len(kept_cols)} targets")
print(f"   Dropped: {len(dropped_cols)} targets (>{NAN_THRESHOLD * 100:.0f}% NaN)")
if len(dropped_cols) > 0:
    for j in dropped_cols:
        print(f"      - {target_names[j]} ({nan_rates[j] * 100:.1f}% NaN)")

# Subset to kept columns
Y_kept = Y[:, kept_cols]
kept_target_names = [target_names[j] for j in kept_cols]

# Morris requires complete trajectories — drop rows with any NaN
# Since Morris uses trajectory structure, we need to drop entire trajectories
# Each trajectory has (n_params + 1) rows
traj_size = n_params + 1
n_trajectories_total = n_sims // traj_size

# Identify which trajectories have NaN rows
traj_has_nan = []
for t in range(n_trajectories_total):
    start = t * traj_size
    end = start + traj_size
    traj_has_nan.append(np.any(np.isnan(Y_kept[start:end])))

good_trajs = [t for t in range(n_trajectories_total) if not traj_has_nan[t]]
bad_trajs = [t for t in range(n_trajectories_total) if traj_has_nan[t]]

print(f"   Complete trajectories: {len(good_trajs)}/{n_trajectories_total}")
if bad_trajs:
    print(f"   Dropped trajectories (contain NaN): {bad_trajs}")

# Rebuild filtered X and Y using only complete trajectories
good_rows = []
for t in good_trajs:
    start = t * traj_size
    end = start + traj_size
    good_rows.extend(range(start, end))

X_filtered = X_log10[good_rows]
Y_filtered = Y_kept[good_rows]
n_good_trajs = len(good_trajs)

print(f"   Filtered DOE: {X_filtered.shape[0]} rows, {Y_filtered.shape[1]} outputs")
print(f"   Effective r = {n_good_trajs}")

if n_good_trajs < 5:
    print("\n   ERROR: Too few complete trajectories for reliable Morris analysis.")
    print("   Consider increasing N_TRAJECTORIES or checking model stability.")
    sys.exit(1)

# ============================================================================
# 5. Morris analysis per output
# ============================================================================
print(f"\n5. Running Morris analysis for {len(kept_target_names)} targets...")

# Update problem for filtered trajectories
problem_filtered = {
    'num_vars': n_params,
    'names': param_names,
    'bounds': log10_bounds,
}

results = {}
for j, target_name in enumerate(kept_target_names):
    Si = morris_analyzer.analyze(
        problem_filtered,
        X_filtered,
        Y_filtered[:, j],
        conf_level=0.95,
        num_levels=NUM_LEVELS,
    )
    results[target_name] = Si

print(f"   Done. Analyzed {len(results)} targets.")

# ============================================================================
# 6. Export tabular results
# ============================================================================
print(f"\n6. Exporting results to {RESULTS_DIR}/...")
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

# Per-target ranking CSVs
for target_name, Si in results.items():
    df = pd.DataFrame({
        'parameter': param_names,
        'mu_star': Si['mu_star'],
        'mu_star_conf': Si['mu_star_conf'],
        'sigma': Si['sigma'],
        'mu': Si['mu'],
    })
    df = df.sort_values('mu_star', ascending=False)
    safe_name = target_name.replace('/', '_').replace(' ', '_')
    df.to_csv(RESULTS_DIR / f'morris_{safe_name}.csv', index=False)

# Summary heatmap data: (params x targets) of mu_star
mu_star_matrix = np.zeros((n_params, len(kept_target_names)))
for j, target_name in enumerate(kept_target_names):
    mu_star_matrix[:, j] = results[target_name]['mu_star']

mu_star_df = pd.DataFrame(
    mu_star_matrix,
    index=param_names,
    columns=kept_target_names,
)
mu_star_df.to_csv(RESULTS_DIR / 'mu_star_matrix.csv')

# Aggregate ranking: mean mu_star across all targets
mean_mu_star = mu_star_matrix.mean(axis=1)
aggregate_df = pd.DataFrame({
    'parameter': param_names,
    'mean_mu_star': mean_mu_star,
    'max_mu_star': mu_star_matrix.max(axis=1),
    'n_targets_top20': [(mu_star_matrix[i] >= np.sort(mu_star_matrix[:, j])[-min(TOP_N_PARAMS, n_params)]
                          ).sum() if False else 0 for i, _ in enumerate(param_names)],
})

# Compute n_targets_top20 properly: for each param, count how many targets it's in the top 20
n_targets_influential = np.zeros(n_params, dtype=int)
for j in range(len(kept_target_names)):
    col = mu_star_matrix[:, j]
    threshold = np.sort(col)[-min(TOP_N_PARAMS, n_params)]
    n_targets_influential += (col >= threshold).astype(int)

aggregate_df['n_targets_top20'] = n_targets_influential
aggregate_df = aggregate_df.sort_values('mean_mu_star', ascending=False)
aggregate_df.to_csv(RESULTS_DIR / 'aggregate_parameter_ranking.csv', index=False)

print(f"   Saved {len(results)} per-target CSVs")
print(f"   Saved mu_star_matrix.csv ({mu_star_matrix.shape})")
print(f"   Saved aggregate_parameter_ranking.csv")

# Print top 20 overall
print(f"\n   Top {TOP_N_PARAMS} parameters by mean mu_star across all targets:")
for i, row in aggregate_df.head(TOP_N_PARAMS).iterrows():
    print(f"      {row['parameter']:40s}  mean_mu*={row['mean_mu_star']:.4e}  "
          f"max_mu*={row['max_mu_star']:.4e}  influential_for={row['n_targets_top20']} targets")

# ============================================================================
# 7. Visualizations
# ============================================================================
print(f"\n7. Generating figures in {FIG_DIR}/...")
FIG_DIR.mkdir(parents=True, exist_ok=True)

# --- 7a. Per-output horizontal bar plots (top-N params by mu_star) ---
print("   7a. Per-output bar plots...")
for target_name, Si in results.items():
    mu_star = Si['mu_star']
    mu_star_conf = Si['mu_star_conf']

    # Sort by mu_star descending, take top N
    order = np.argsort(mu_star)[::-1][:TOP_N_PARAMS]

    fig, ax = plt.subplots(figsize=(10, 8))
    y_pos = np.arange(len(order))
    bars = ax.barh(
        y_pos,
        mu_star[order],
        xerr=mu_star_conf[order],
        align='center',
        color='steelblue',
        edgecolor='white',
        capsize=3,
    )
    ax.set_yticks(y_pos)
    ax.set_yticklabels([param_names[i] for i in order], fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel('$\\mu^*$ (Mean Absolute Elementary Effect)')
    ax.set_title(f'Morris Screening: {target_name}', fontsize=11)
    ax.grid(axis='x', alpha=0.3)
    plt.tight_layout()

    safe_name = target_name.replace('/', '_').replace(' ', '_')
    fig.savefig(FIG_DIR / f'bar_{safe_name}.png', dpi=150, bbox_inches='tight')
    plt.close(fig)

# --- 7b. Morris scatter plots (mu_star vs sigma) ---
print("   7b. Morris scatter plots (mu* vs sigma)...")
for target_name, Si in results.items():
    mu_star = Si['mu_star']
    sigma = Si['sigma']

    fig, ax = plt.subplots(figsize=(8, 8))
    ax.scatter(mu_star, sigma, s=20, alpha=0.6, c='steelblue', edgecolors='white', linewidth=0.5)

    # Label top-10 by mu_star
    top10 = np.argsort(mu_star)[::-1][:10]
    for idx in top10:
        ax.annotate(
            param_names[idx],
            (mu_star[idx], sigma[idx]),
            fontsize=6,
            alpha=0.8,
            textcoords='offset points',
            xytext=(5, 3),
        )

    # Diagonal line: sigma = mu_star (interaction boundary)
    max_val = max(mu_star.max(), sigma.max()) * 1.1
    ax.plot([0, max_val], [0, max_val], 'k--', alpha=0.3, label='$\\sigma = \\mu^*$')
    ax.set_xlabel('$\\mu^*$ (Mean Absolute Elementary Effect)')
    ax.set_ylabel('$\\sigma$ (Std of Elementary Effects)')
    ax.set_title(f'Morris Plot: {target_name}', fontsize=11)
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    plt.tight_layout()

    safe_name = target_name.replace('/', '_').replace(' ', '_')
    fig.savefig(FIG_DIR / f'scatter_{safe_name}.png', dpi=150, bbox_inches='tight')
    plt.close(fig)

# --- 7c. Summary heatmap (params x outputs colored by mu_star) ---
print("   7c. Summary heatmap...")

# Filter to params that are in top-20 for at least one output
influential_mask = n_targets_influential > 0
influential_params = [p for p, m in zip(param_names, influential_mask) if m]
influential_indices = [i for i, m in enumerate(influential_mask) if m]

if len(influential_params) > 0:
    heatmap_data = mu_star_matrix[influential_indices, :]

    # Normalize each column (target) to [0, 1] for better visual comparison
    col_max = heatmap_data.max(axis=0, keepdims=True)
    col_max[col_max == 0] = 1  # avoid division by zero
    heatmap_norm = heatmap_data / col_max

    # Truncate target names for readability
    short_targets = [t[:30] for t in kept_target_names]

    fig, ax = plt.subplots(figsize=(max(14, len(kept_target_names) * 0.4),
                                     max(8, len(influential_params) * 0.3)))
    im = ax.imshow(heatmap_norm, aspect='auto', cmap='YlOrRd', interpolation='nearest')
    ax.set_xticks(range(len(short_targets)))
    ax.set_xticklabels(short_targets, rotation=90, fontsize=6, ha='right')
    ax.set_yticks(range(len(influential_params)))
    ax.set_yticklabels(influential_params, fontsize=7)
    ax.set_title('Morris $\\mu^*$ Heatmap (column-normalized)', fontsize=12)
    plt.colorbar(im, ax=ax, label='Normalized $\\mu^*$', shrink=0.8)
    plt.tight_layout()
    fig.savefig(FIG_DIR / 'heatmap_mu_star.png', dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f"      {len(influential_params)} influential params shown in heatmap")
else:
    print("      No influential parameters found (all mu_star ~ 0)")

# --- 7d. Aggregate bar plot: top parameters across all targets ---
print("   7d. Aggregate ranking bar plot...")
top_agg = aggregate_df.head(TOP_N_PARAMS)

fig, ax = plt.subplots(figsize=(10, 8))
y_pos = np.arange(len(top_agg))
ax.barh(y_pos, top_agg['mean_mu_star'].values, color='steelblue', edgecolor='white')
ax.set_yticks(y_pos)
ax.set_yticklabels(top_agg['parameter'].values, fontsize=8)
ax.invert_yaxis()
ax.set_xlabel('Mean $\\mu^*$ across all calibration targets')
ax.set_title(f'Top {TOP_N_PARAMS} Most Influential Parameters (Aggregated)', fontsize=12)
ax.grid(axis='x', alpha=0.3)
plt.tight_layout()
fig.savefig(FIG_DIR / 'aggregate_ranking.png', dpi=150, bbox_inches='tight')
plt.close(fig)

# ============================================================================
# Summary
# ============================================================================
print("\n" + "=" * 80)
print("MORRIS SENSITIVITY ANALYSIS COMPLETE")
print("=" * 80)
print(f"\n  Parameters:          {n_params}")
if RESTRICTION_ESTIMATOR_DIR is not None:
    print(f"  Pre-filtering:       classifier from {RESTRICTION_ESTIMATOR_DIR}")
print(f"  Trajectories:        {n_good_trajs} (of {n_trajectories_total} generated)")
print(f"  Total simulations:   {X_filtered.shape[0]} (after NaN filtering)")
print(f"  Targets analyzed:    {len(kept_target_names)}/{len(target_names)}")
print(f"  Figures:             {FIG_DIR}/")
print(f"  Results:             {RESULTS_DIR}/")
print(f"\n  Key files:")
print(f"    aggregate_parameter_ranking.csv  - Overall parameter importance")
print(f"    mu_star_matrix.csv               - Full (params x targets) matrix")
print(f"    heatmap_mu_star.png              - Visual overview")
print(f"    aggregate_ranking.png            - Top parameters bar chart")
