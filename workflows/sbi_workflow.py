#!/usr/bin/env python3
"""
SBI Workflow for PDAC QSP Model — Baseline Scenario (All Parameters)

Clean pipeline: simulate → prior predictive → train NPE → posterior → posterior predictive.

Sections:
1. Config + setup
2. Load & process simulations
3. Prior predictive check (structural misspecification)
4. Train NPE
5. Evaluate NPE (θ-space)
6. Posterior from observed data
7. Posterior predictive check (actual simulations)
8. Save

Usage:
    python workflows/sbi_workflow.py
"""

import sys
import time
from pathlib import Path
import numpy as np
import torch
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats as sp_stats

from sbi.inference import NPE
from sbi.neural_nets import posterior_nn

from qsp_hpc import QSPSimulator
from qsp_sbi.inference import (
    get_observed_data,
    convert_posterior_samples_to_original_space,
    plot_posterior_vs_prior_marginals,
    sbi_recovery,
    sbi_z_score_contraction,
    sbi_loo_predictive_check,
    sbi_posterior_predictive_coverage,
    save_diagnostics,
)
from qsp_sbi.inference.data_processing import _filter_nans, _split_data, _transform_data, add_observation_noise
from qsp_sbi.inference.gaussian_copula_transform import transform_to_normal_from_array
from qsp_sbi.priors import load_prior, transform_lognormal_prior_to_normal


def participation_ratio(X):
    """Participation ratio of covariance eigenvalue spectrum.

    k_eff = (sum lambda_i)^2 / sum(lambda_i^2)

    Equals n if all eigenvalues equal, <n if correlated. Estimates effective
    degrees of freedom for chi^2 reference distribution of Mahalanobis D^2.
    """
    cov = np.cov(X, rowvar=False)
    eigenvalues = np.linalg.eigvalsh(cov)
    eigenvalues = eigenvalues[eigenvalues > 0]
    k_eff = float(np.sum(eigenvalues)**2 / np.sum(eigenvalues**2))
    return k_eff, eigenvalues


# ============================================================================
# 1. CONFIG + SETUP
# ============================================================================

MODEL_VERSION = 'baseline_allparams_v4'
MODEL_DESCRIPTION = 'PDAC baseline SBI: all params, calibration targets from YAMLs'
MODEL_SCRIPT = 'immune_oncology_model_PDAC'
SCENARIO = 'baseline_no_treatment'

PRIORS_CSV = 'scenarios/pdac_priors.csv'
CALIBRATION_TARGETS_DIR = 'calibration_targets/baseline_no_treatment'
SPECIES_UNITS_FILE = 'batch_jobs/input_data/species_units.json'

# Parameter selection via PRCC tiers (None = use all parameters from priors CSV)
PRCC_RANKING_CSV = 'results/prcc_sensitivity/aggregate_parameter_ranking.csv'
PRCC_TIER = 1   # 1=top30, 2=top70, 3=all-significant, None=all
TIER_CUTOFFS = {1: 30, 2: 70, 3: 112}  # cumulative rank thresholds

NUM_TOTAL_SIMULATIONS = 5e2
MAX_TASKS = 40
SEED = 2025
CACHE_SAMPLING_SEED = 2025
SPLIT_SEED = 2027

N_PLOT_PARAMS = 20
N_POSTERIOR_SIMS = 500

NPE_HIDDEN_FEATURES = 32
NPE_NUM_TRANSFORMS = 3
NPE_NUM_BINS = 10
NPE_TRAINING_BATCH_SIZE = 128
NPE_MAX_EPOCHS = 500

tier_suffix = f'_tier{PRCC_TIER}' if PRCC_TIER is not None else ''
SAVE_DIR = Path(f'figures/sbi_baseline{tier_suffix}')
SAVE_DIR.mkdir(parents=True, exist_ok=True)

print("=" * 80)

tier_label = f"PRCC TIER {PRCC_TIER} ({TIER_CUTOFFS[PRCC_TIER]} PARAMS)" if PRCC_TIER is not None else "ALL PARAMETERS"
print(f"SBI WORKFLOW: BASELINE SCENARIO — {tier_label}")
print("=" * 80)

# ============================================================================
# 2. LOAD & PROCESS SIMULATIONS
# ============================================================================
print("\n" + "=" * 80)
print("2. LOAD & PROCESS SIMULATIONS")
print("=" * 80)

sim = QSPSimulator(
    priors_csv=PRIORS_CSV,
    calibration_targets=CALIBRATION_TARGETS_DIR,
    species_units_file=SPECIES_UNITS_FILE,
    model_script=MODEL_SCRIPT,
    model_version=MODEL_VERSION,
    model_description=MODEL_DESCRIPTION,
    scenario=SCENARIO,
    project_root=Path('.').resolve(),
    max_tasks=MAX_TASKS,
    verbose=True,
    seed=SEED,
    cache_sampling_seed=CACHE_SAMPLING_SEED,
)

theta, x_raw = sim(NUM_TOTAL_SIMULATIONS)
print(f"  Loaded: theta {theta.shape}, x {x_raw.shape}")

target_df = sim._test_stats_df.copy()
observable_names = target_df['test_statistic_id'].tolist()
num_observables = len(observable_names)

# Save summary CSV for observed data loading
Path('cache').mkdir(exist_ok=True)
summary_csv_path = 'cache/baseline_calibration_targets_summary.csv'
target_df.to_csv(summary_csv_path, index=False)

priors_df = pd.read_csv(PRIORS_CSV)
param_names = priors_df['name'].tolist()
num_params_full = len(param_names)

# PRCC tier filtering: select parameter subset for NPE training
if PRCC_TIER is not None:
    ranking_df = pd.read_csv(PRCC_RANKING_CSV)
    n_keep = TIER_CUTOFFS[PRCC_TIER]
    selected_params = set(ranking_df[ranking_df['rank_prcc'] <= n_keep]['parameter'].tolist())
    param_indices = [i for i, n in enumerate(param_names) if n in selected_params]
    param_names_full = param_names
    param_names = [param_names[i] for i in param_indices]
    num_params = len(param_names)
    # Subset theta columns (simulator returns all params; keep only selected)
    theta = theta[:, param_indices]
    print(f"  PRCC tier {PRCC_TIER}: {num_params}/{num_params_full} parameters (rank <= {n_keep})")
    print(f"  Top 5: {', '.join(param_names[:5])}")
else:
    param_indices = None
    param_names_full = param_names
    num_params = num_params_full

print(f"  Parameters: {num_params}, Observables: {num_observables}")

# Replace inf with NaN
n_inf = np.isinf(x_raw).sum()
if n_inf > 0:
    print(f"  Replacing {n_inf} inf values with NaN")
    x_raw[np.isinf(x_raw)] = np.nan

# Filter NaN rows
theta_clean, x_clean = _filter_nans(theta, x_raw)
n_survived = len(theta_clean)
print(f"  After NaN filter: {n_survived}/{len(theta)} survived ({n_survived/len(theta):.0%})")

# Train/test split
theta_train_np, theta_test_np, x_train_np, x_test_np = _split_data(
    theta_clean, x_clean, test_fraction=0.1, seed=SPLIT_SEED
)
x_train_raw = x_train_np.copy()

# Add observation noise (SEM-scaled: population CI / sqrt(n))
x_train_np = add_observation_noise(
    x_train_np,
    ci95_lower=target_df['ci95_lower'].values,
    ci95_upper=target_df['ci95_upper'].values,
    medians=target_df['median'].values,
    seed=SEED + 1,
    sample_sizes=target_df['sample_size'].values,
)

# Gaussian copula + log transform
theta_train, x_train, theta_test, x_test, obs_quantiles = _transform_data(
    theta_train_np, x_train_np, theta_test_np, x_test_np
)
print(f"  Train: theta {theta_train.shape}, x {x_train.shape}")
print(f"  Test:  theta {theta_test.shape}, x {x_test.shape}")

# Load observed data (needed for prior predictive check and later posterior sampling)
obs_original = get_observed_data(summary_csv_path, value_column='median')
obs_values = np.array([np.squeeze(obs_original[name]) for name in observable_names])
obs_transformed = transform_to_normal_from_array(obs_values[np.newaxis, :], obs_quantiles)[0]
obs_transformed_tensor = torch.tensor(obs_transformed, dtype=torch.float32).unsqueeze(0)


print(f"  Observed data: {num_observables} observables loaded")

# ============================================================================
# 3. PRIOR PREDICTIVE CHECK (structural misspecification)
# ============================================================================
print("\n" + "=" * 80)
print("3. PRIOR PREDICTIVE CHECK")
print("=" * 80)
print("  LOO decomposition of Mahalanobis D² — identifies which observables")
print("  the model structurally cannot match (before any training)...\n")

x_train_copula = x_train.numpy() if torch.is_tensor(x_train) else x_train

loo_prior_df, fig_loo_prior = sbi_loo_predictive_check(
    x_train_copula, obs_transformed, observable_names,
)
fig_loo_prior.savefig(SAVE_DIR / 'loo_prior_predictive.png', dpi=150, bbox_inches='tight')
plt.close(fig_loo_prior)

k_eff_prior, _ = participation_ratio(x_train_copula)
d2_prior = loo_prior_df['d_full'].iloc[0]
chi2_p_prior = 1 - sp_stats.chi2.cdf(d2_prior, df=k_eff_prior)
d2_z_prior = (d2_prior - k_eff_prior) / np.sqrt(2 * k_eff_prior)

print(f"  D² = {d2_prior:.1f}, k_eff = {k_eff_prior:.1f}/{num_observables}, "
      f"χ²(k_eff) p = {chi2_p_prior:.3f} ({d2_z_prior:+.1f}σ)")

print(f"\n  Top 5 structural misspecification drivers:")
for _, row in loo_prior_df.head(5).iterrows():
    print(f"    {row['observable']}: influence = {row['influence']:.1f}")

# Per-observable prior predictive histograms (raw simulator outputs vs observed)
print("\n  Per-observable prior predictive coverage:")
prior_pred_df, fig_prior_pred = sbi_posterior_predictive_coverage(
    x_train_raw, obs_original, observable_names, log_scale=True
)
fig_prior_pred.suptitle('Prior predictive coverage', fontsize=14)
fig_prior_pred.savefig(SAVE_DIR / 'prior_predictive_coverage.png', dpi=150, bbox_inches='tight')
plt.close(fig_prior_pred)

n_prior_in_ci = int(prior_pred_df['in_90ci'].sum())
print(f"  {n_prior_in_ci}/{num_observables} observables within 90% prior predictive CI")
for _, row in prior_pred_df[~prior_pred_df['in_90ci']].iterrows():
    print(f"    OUTSIDE: {row['observable']}: obs={row['obs_value']:.3g}, "
          f"90%CI=[{row['pp_q05']:.3g}, {row['pp_q95']:.3g}], p={row['p_value']:.4f}")

# ============================================================================
# 4. TRAIN NPE
# ============================================================================
print("\n" + "=" * 80)
print("4. TRAIN NPE")
print("=" * 80)

prior_lognormal_full = load_prior(PRIORS_CSV)
if param_indices is not None:
    from sbi.utils import MultipleIndependent
    prior_lognormal = MultipleIndependent([prior_lognormal_full.dists[i] for i in param_indices])
else:
    prior_lognormal = prior_lognormal_full
prior_normal = transform_lognormal_prior_to_normal(prior_lognormal)
prior_var = torch.var(prior_normal.sample((2000,)), dim=0).numpy()
print(f"  Prior: {len(prior_normal.dists)}D (log-Normal space)")

density_estimator = posterior_nn(
    model='nsf',
    hidden_features=NPE_HIDDEN_FEATURES,
    num_transforms=NPE_NUM_TRANSFORMS,
    num_bins=NPE_NUM_BINS,
)
print(f"  NSF: {NPE_NUM_TRANSFORMS} transforms, {NPE_HIDDEN_FEATURES} hidden, {NPE_NUM_BINS} bins")

inference = NPE(prior=prior_normal, density_estimator=density_estimator)
inference = inference.append_simulations(theta_train, x_train)
estimator = inference.train(
    training_batch_size=NPE_TRAINING_BATCH_SIZE,
    max_num_epochs=NPE_MAX_EPOCHS,
    show_train_summary=True,
)
posterior = inference.build_posterior()

# Learning curve diagnostics
train_losses = inference._summary['training_loss']
val_losses = inference._summary['validation_loss']
n_epochs = len(train_losses)
best_val_loss = inference._summary['best_validation_loss'][-1]
n_nn_params = sum(p.numel() for p in estimator.parameters())
print(f"  Training complete: {n_epochs} epochs, best val loss = {best_val_loss:.4f}")
print(f"  NN parameters: {n_nn_params:,}")

# Check for underfitting: val loss still decreasing at end
if n_epochs >= NPE_MAX_EPOCHS:
    print(f"  WARNING: hit max_epochs ({NPE_MAX_EPOCHS}) — training may not have converged")
    recent_val = val_losses[-5:]
    if len(recent_val) >= 5 and recent_val[-1] < recent_val[0]:
        print(f"  WARNING: val loss still decreasing ({recent_val[0]:.4f} → {recent_val[-1]:.4f})")

# Save learning curve
lc_df = pd.DataFrame({
    'epoch': range(1, n_epochs + 1),
    'train_loss': train_losses,
    'val_loss': val_losses,
})
lc_df.to_csv(SAVE_DIR / 'learning_curve.csv', index=False)

# Plot learning curve
fig_lc, ax_lc = plt.subplots(figsize=(8, 4))
ax_lc.plot(lc_df['epoch'], lc_df['train_loss'], label='Train', alpha=0.8)
ax_lc.plot(lc_df['epoch'], lc_df['val_loss'], label='Validation', alpha=0.8)
ax_lc.axhline(best_val_loss, color='gray', linestyle='--', linewidth=0.8, label=f'Best val: {best_val_loss:.4f}')
ax_lc.set_xlabel('Epoch')
ax_lc.set_ylabel('Loss')
ax_lc.set_title(f'NPE training ({num_params} params, {n_nn_params:,} NN params)')
ax_lc.legend()
fig_lc.tight_layout()
fig_lc.savefig(SAVE_DIR / 'learning_curve.png', dpi=150, bbox_inches='tight')
plt.close(fig_lc)

# ============================================================================
# 5. EVALUATE NPE (θ-space)
# ============================================================================
print("\n" + "=" * 80)
print("5. EVALUATE NPE (θ-SPACE)")
print("=" * 80)

print("  Sampling posterior for test observations (200 samples each)...")
with torch.no_grad():
    samples = posterior.posterior_estimator.sample(
        torch.Size([200]), condition=x_test
    )

# R² recovery
_, _, r2_values = sbi_recovery(samples, theta_test, param_names, plot=False)
r2_array = np.array([r2_values[name] for name in param_names])
r2_ranking = np.argsort(r2_array)[::-1]
plot_indices = r2_ranking[:N_PLOT_PARAMS].tolist()

print(f"\n  R² recovery — top 5:")
for i in r2_ranking[:5]:
    print(f"    {param_names[i]}: R² = {r2_array[i]:.3f}")
print(f"  R² recovery — bottom 5:")
for i in r2_ranking[-5:]:
    print(f"    {param_names[i]}: R² = {r2_array[i]:.3f}")

fig_recovery, _, _ = sbi_recovery(samples, theta_test, param_names, param_indices=plot_indices)
fig_recovery.savefig(SAVE_DIR / 'recovery.png', dpi=150, bbox_inches='tight')
plt.close(fig_recovery)

# Z-score contraction
_, _, z_scores, contractions = sbi_z_score_contraction(
    samples, theta_test, prior_normal, param_names, param_indices=plot_indices, prior_var=prior_var
)
median_contraction = float(np.median(contractions))
print(f"\n  Median z-score contraction: {median_contraction:.3f}")
print(f"  (1.0 = no learning, 0.0 = perfect recovery)")

# ============================================================================
# 6. POSTERIOR FROM OBSERVED DATA
# ============================================================================
print("\n" + "=" * 80)
print("6. POSTERIOR FROM OBSERVED DATA")
print("=" * 80)

print(f"  Sampling 2000 posterior draws conditioned on observed data...")
with torch.no_grad():
    post_samples = posterior.posterior_estimator.sample(
        torch.Size([2000]), condition=obs_transformed_tensor
    ).squeeze(1)

post_samples_dict = convert_posterior_samples_to_original_space(post_samples, param_names)
print(f"  Posterior samples: {post_samples.shape}")

# Quick summary
post_df_summary = pd.DataFrame(post_samples_dict).describe(percentiles=[0.05, 0.5, 0.95]).T
print(f"  Posterior summary (top 5 by R²):")
for i in r2_ranking[:5]:
    name = param_names[i]
    row = post_df_summary.loc[name]
    print(f"    {name}: median={row['50%']:.3g}, 90%CI=[{row['5%']:.3g}, {row['95%']:.3g}]")

# Prior vs posterior marginals (top N by R²)
print(f"\n  Plotting posterior vs prior marginals (top {N_PLOT_PARAMS} params by R²)...")
fig_vs_prior, _ = plot_posterior_vs_prior_marginals(
    post_samples_dict,
    priors_csv=PRIORS_CSV,
    param_names=param_names,
    n_prior_samples=5000,
    log_transform=True,
    figsize=(20, 16),
    param_indices=plot_indices,
)
fig_vs_prior.savefig(SAVE_DIR / 'posterior_vs_prior.png', dpi=150, bbox_inches='tight')
plt.close(fig_vs_prior)
print(f"  Saved to {SAVE_DIR}/posterior_vs_prior.png")

# ============================================================================
# 7. POSTERIOR PREDICTIVE CHECK (actual simulations)
# ============================================================================
print("\n" + "=" * 80)
print("7. POSTERIOR PREDICTIVE CHECK (ACTUAL SIMULATIONS)")
print("=" * 80)

# --- 7a. Run posterior predictive simulations ---
print(f"\n  Subsampling {N_POSTERIOR_SIMS} posterior draws for simulation...")
rng = np.random.default_rng(SEED)
idx = rng.choice(post_samples.shape[0], size=N_POSTERIOR_SIMS, replace=False)
theta_posterior = post_samples[idx].numpy() if torch.is_tensor(post_samples) else post_samples[idx]

# Convert from log-space to original parameter space for simulation
# If using tier subset, embed posterior draws back into full param space
if param_indices is not None:
    prior_normal_full = transform_lognormal_prior_to_normal(prior_lognormal_full)
    n_post = theta_posterior.shape[0]
    # Sample non-selected params from full prior (log-space)
    torch.manual_seed(SEED + 42)
    prior_fill = prior_normal_full.sample((n_post,)).numpy()
    theta_posterior_full = prior_fill.copy()
    # Overwrite selected columns with posterior draws
    for j_sub, j_full in enumerate(param_indices):
        theta_posterior_full[:, j_full] = theta_posterior[:, j_sub]
    theta_posterior_orig = np.exp(theta_posterior_full)
    print(f"  Embedded {num_params} posterior params into {num_params_full}-dim space (rest from prior)")
else:
    theta_posterior_orig = np.exp(theta_posterior)

print(f"  Running {N_POSTERIOR_SIMS} posterior predictive simulations...")
t0 = time.time()
x_posterior_pred = sim.simulate_with_parameters(theta_posterior_orig)
elapsed = time.time() - t0
print(f"  Simulations complete in {elapsed:.0f}s")

# Filter NaN rows
valid_mask = np.all(np.isfinite(x_posterior_pred), axis=1)
x_posterior_pred_clean = x_posterior_pred[valid_mask]
print(f"  Valid posterior predictive sims: {valid_mask.sum()}/{N_POSTERIOR_SIMS}")

# --- 7b. Per-observable coverage ---
print("\n  Per-observable posterior predictive coverage:")
coverage_df, fig_coverage = sbi_posterior_predictive_coverage(
    x_posterior_pred_clean, obs_original, observable_names, log_scale=True
)
fig_coverage.savefig(SAVE_DIR / 'posterior_predictive_coverage.png', dpi=150, bbox_inches='tight')
plt.close(fig_coverage)

n_in_ci = int(coverage_df['in_90ci'].sum())
print(f"  {n_in_ci}/{num_observables} observables within 90% posterior predictive CI")
for _, row in coverage_df[~coverage_df['in_90ci']].iterrows():
    print(f"    OUTSIDE: {row['observable']}: obs={row['obs_value']:.3g}, "
          f"90%CI=[{row['pp_q05']:.3g}, {row['pp_q95']:.3g}], p={row['p_value']:.4f}")

# --- 7b'. Prior vs posterior predictive histograms ---
print("\n  Plotting prior vs posterior predictive histograms...")
n_obs = len(observable_names)
ncols = 6
nrows = int(np.ceil(n_obs / ncols))
fig_pp, axes_pp = plt.subplots(nrows, ncols, figsize=(ncols * 4.5, nrows * 3.5))
axes_pp = axes_pp.flatten()

for k in range(n_obs):
    ax = axes_pp[k]
    prior_vals = x_train_raw[:, k]
    post_vals = x_posterior_pred_clean[:, k]
    obs_val = float(np.squeeze(obs_original[observable_names[k]]))

    # Use log scale if values span > 2 orders of magnitude
    all_vals = np.concatenate([prior_vals[np.isfinite(prior_vals)],
                               post_vals[np.isfinite(post_vals)]])
    use_log = (all_vals.max() / max(all_vals.min(), 1e-30)) > 100

    if use_log:
        prior_vals = np.log10(np.clip(prior_vals, 1e-30, None))
        post_vals = np.log10(np.clip(post_vals, 1e-30, None))
        obs_val = np.log10(max(obs_val, 1e-30))

    bins = np.linspace(
        min(np.nanquantile(prior_vals, 0.01), np.nanquantile(post_vals, 0.01)),
        max(np.nanquantile(prior_vals, 0.99), np.nanquantile(post_vals, 0.99)),
        40,
    )

    ax.hist(prior_vals, bins=bins, alpha=0.4, density=True, color='steelblue', label='Prior')
    ax.hist(post_vals, bins=bins, alpha=0.6, density=True, color='coral', label='Posterior')
    ax.axvline(obs_val, color='black', linewidth=1.5, linestyle='--', label='Observed')
    name = observable_names[k]
    ax.set_title(name[:30], fontsize=12)
    ax.tick_params(labelsize=10)
    if use_log:
        ax.set_xlabel('log₁₀', fontsize=10)

# Hide unused axes
for k in range(n_obs, len(axes_pp)):
    axes_pp[k].set_visible(False)

# Single legend
handles, labels = axes_pp[0].get_legend_handles_labels()
fig_pp.legend(handles, labels, loc='upper right', fontsize=13)
fig_pp.suptitle('Prior vs Posterior Predictive', fontsize=18)
fig_pp.tight_layout(rect=[0, 0, 1, 0.96])
fig_pp.savefig(SAVE_DIR / 'prior_vs_posterior_predictive.png', dpi=150, bbox_inches='tight')
plt.close(fig_pp)
print(f"  Saved to {SAVE_DIR}/prior_vs_posterior_predictive.png")

# --- 7b''. Prior vs posterior predictive in TRANSFORMED (copula) space ---
print("\n  Plotting prior vs posterior predictive in transformed space...")
# Transform prior predictive (raw training data before noise) and posterior predictive
x_prior_transformed = transform_to_normal_from_array(x_train_raw, obs_quantiles)
x_post_transformed = transform_to_normal_from_array(x_posterior_pred_clean, obs_quantiles)

fig_pp_t, axes_pp_t = plt.subplots(nrows, ncols, figsize=(ncols * 4.5, nrows * 3.5))
axes_pp_t = axes_pp_t.flatten()

for k in range(n_obs):
    ax = axes_pp_t[k]
    prior_t = x_prior_transformed[:, k]
    post_t = x_post_transformed[:, k]
    obs_t = obs_transformed[k]

    # Filter non-finite
    prior_t = prior_t[np.isfinite(prior_t)]
    post_t = post_t[np.isfinite(post_t)]

    if len(prior_t) == 0:
        ax.set_title(observable_names[k][:30] + ' (empty)', fontsize=12)
        continue

    bins_t = np.linspace(
        min(np.quantile(prior_t, 0.01), np.quantile(post_t, 0.01) if len(post_t) > 0 else 0),
        max(np.quantile(prior_t, 0.99), np.quantile(post_t, 0.99) if len(post_t) > 0 else 0),
        40,
    )

    ax.hist(prior_t, bins=bins_t, alpha=0.4, density=True, color='steelblue', label='Prior')
    if len(post_t) > 0:
        ax.hist(post_t, bins=bins_t, alpha=0.6, density=True, color='coral', label='Posterior')
    ax.axvline(obs_t, color='black', linewidth=1.5, linestyle='--', label='Observed')
    ax.set_title(observable_names[k][:30], fontsize=12)
    ax.tick_params(labelsize=10)
    ax.set_xlabel('z-score', fontsize=10)

for k in range(n_obs, len(axes_pp_t)):
    axes_pp_t[k].set_visible(False)

handles_t, labels_t = axes_pp_t[0].get_legend_handles_labels()
fig_pp_t.legend(handles_t, labels_t, loc='upper right', fontsize=13)
fig_pp_t.suptitle('Prior vs Posterior Predictive (Copula-Transformed Space)', fontsize=18)
fig_pp_t.tight_layout(rect=[0, 0, 1, 0.96])
fig_pp_t.savefig(SAVE_DIR / 'prior_vs_posterior_predictive_transformed.png', dpi=150, bbox_inches='tight')
plt.close(fig_pp_t)
print(f"  Saved to {SAVE_DIR}/prior_vs_posterior_predictive_transformed.png")

# --- 7b'''. Numerical summary: per-observable predictive stats in both spaces ---
print("\n  Per-observable predictive summary (raw + transformed spaces):")
pred_summary_rows = []
for k in range(n_obs):
    name = observable_names[k]
    obs_val = float(np.squeeze(obs_original[name]))

    # Raw space
    prior_raw_k = x_train_raw[:, k]
    post_raw_k = x_posterior_pred_clean[:, k]
    prior_raw_k = prior_raw_k[np.isfinite(prior_raw_k)]
    post_raw_k = post_raw_k[np.isfinite(post_raw_k)]

    # Transformed space
    prior_t_k = x_prior_transformed[:, k]
    post_t_k = x_post_transformed[:, k]
    obs_t_k = obs_transformed[k]
    prior_t_k = prior_t_k[np.isfinite(prior_t_k)]
    post_t_k = post_t_k[np.isfinite(post_t_k)]

    # Boundary pile-up: fraction of prior sims at mode (within 1% of range)
    if len(prior_raw_k) > 0:
        raw_range = np.ptp(prior_raw_k) if np.ptp(prior_raw_k) > 0 else 1.0
        mode_bin_width = raw_range * 0.01
        hist_counts, hist_edges = np.histogram(prior_raw_k, bins=100)
        pileup_frac = float(hist_counts.max() / len(prior_raw_k))
    else:
        pileup_frac = np.nan

    # KL-like shift: difference in medians (transformed space, in σ units)
    prior_t_med = float(np.median(prior_t_k)) if len(prior_t_k) > 0 else np.nan
    post_t_med = float(np.median(post_t_k)) if len(post_t_k) > 0 else np.nan
    shift_sigma = post_t_med - prior_t_med

    # Posterior narrowing: ratio of IQRs
    prior_t_iqr = float(np.subtract(*np.percentile(prior_t_k, [75, 25]))) if len(prior_t_k) > 1 else np.nan
    post_t_iqr = float(np.subtract(*np.percentile(post_t_k, [75, 25]))) if len(post_t_k) > 1 else np.nan
    iqr_ratio = post_t_iqr / prior_t_iqr if prior_t_iqr > 0 else np.nan

    pred_summary_rows.append({
        'observable': name,
        'obs_raw': obs_val,
        'prior_med_raw': float(np.median(prior_raw_k)) if len(prior_raw_k) > 0 else np.nan,
        'post_med_raw': float(np.median(post_raw_k)) if len(post_raw_k) > 0 else np.nan,
        'prior_q05_raw': float(np.percentile(prior_raw_k, 5)) if len(prior_raw_k) > 0 else np.nan,
        'prior_q95_raw': float(np.percentile(prior_raw_k, 95)) if len(prior_raw_k) > 0 else np.nan,
        'post_q05_raw': float(np.percentile(post_raw_k, 5)) if len(post_raw_k) > 0 else np.nan,
        'post_q95_raw': float(np.percentile(post_raw_k, 95)) if len(post_raw_k) > 0 else np.nan,
        'obs_z': obs_t_k,
        'prior_med_z': prior_t_med,
        'post_med_z': post_t_med,
        'shift_sigma': shift_sigma,
        'iqr_ratio': iqr_ratio,
        'pileup_frac': pileup_frac,
        'n_prior_valid': len(prior_raw_k),
        'n_post_valid': len(post_raw_k),
    })

pred_summary_df = pd.DataFrame(pred_summary_rows)
pred_summary_df.to_csv(SAVE_DIR / 'predictive_summary.csv', index=False)

# Print compact table
print(f"\n  {'Observable':<40s} {'obs_z':>6s} {'shift':>6s} {'IQR↓':>6s} {'pile%':>6s} {'obs_raw':>12s} {'post_med':>12s}")
print(f"  {'─'*40} {'─'*6} {'─'*6} {'─'*6} {'─'*6} {'─'*12} {'─'*12}")
for _, r in pred_summary_df.sort_values('pileup_frac', ascending=False).iterrows():
    print(f"  {r['observable']:<40s} {r['obs_z']:>6.2f} {r['shift_sigma']:>+6.2f} "
          f"{r['iqr_ratio']:>6.2f} {r['pileup_frac']:>5.1%} "
          f"{r['obs_raw']:>12.3g} {r['post_med_raw']:>12.3g}")

# Flag boundary issues
bad_pileup = pred_summary_df[pred_summary_df['pileup_frac'] > 0.3]
if len(bad_pileup) > 0:
    print(f"\n  WARNING: {len(bad_pileup)} observables have >30% pile-up at boundary:")
    for _, r in bad_pileup.iterrows():
        print(f"    {r['observable']}: {r['pileup_frac']:.0%} pile-up")

extreme_obs = pred_summary_df[pred_summary_df['obs_z'].abs() > 2.0]
if len(extreme_obs) > 0:
    print(f"\n  WARNING: {len(extreme_obs)} observables have observed z-score > 2σ from prior median:")
    for _, r in extreme_obs.iterrows():
        print(f"    {r['observable']}: obs_z = {r['obs_z']:+.2f}")

print(f"\n  Full table saved to {SAVE_DIR}/predictive_summary.csv")

# --- 7c. Posterior predictive LOO (calibration quality) ---
print("\n  Posterior predictive LOO decomposition...")
x_pp_copula = transform_to_normal_from_array(x_posterior_pred_clean, obs_quantiles)
valid_copula = np.all(np.isfinite(x_pp_copula), axis=1)
x_pp_copula = x_pp_copula[valid_copula]
print(f"  Copula-transformed posterior predictive: {x_pp_copula.shape[0]} valid samples")

loo_post_df, fig_loo_post = sbi_loo_predictive_check(
    x_pp_copula, obs_transformed, observable_names,
)
fig_loo_post.savefig(SAVE_DIR / 'loo_posterior_predictive.png', dpi=150, bbox_inches='tight')
plt.close(fig_loo_post)

k_eff_post, _ = participation_ratio(x_pp_copula)
d2_post = loo_post_df['d_full'].iloc[0]
chi2_p_post = 1 - sp_stats.chi2.cdf(d2_post, df=k_eff_post)

# --- 7d. Summary table ---
print(f"\n  {'Distribution':<35s} {'k_eff':>6s} {'D²':>7s} {'χ² p':>8s}")
print(f"  {'-'*35} {'-'*6} {'-'*7} {'-'*8}")
print(f"  {'Prior predictive':<35s} {k_eff_prior:6.1f} {d2_prior:7.1f} {chi2_p_prior:8.3f}")
print(f"  {'Posterior predictive (actual sims)':<35s} {k_eff_post:6.1f} {d2_post:7.1f} {chi2_p_post:8.3f}")

print(f"\n  Top 5 posterior misfit drivers:")
for _, row in loo_post_df.head(5).iterrows():
    print(f"    {row['observable']}: influence = {row['influence']:.1f}")

# ============================================================================
# 8. SAVE
# ============================================================================
print("\n" + "=" * 80)
print("8. SAVE RESULTS")
print("=" * 80)

# Posterior samples
posterior_df = pd.DataFrame(post_samples_dict)
posterior_df.to_csv(SAVE_DIR / 'posterior_samples.csv', index=False)
print(f"  Posterior samples: {SAVE_DIR}/posterior_samples.csv")

# Posterior summary
post_summary = posterior_df.describe(percentiles=[0.025, 0.25, 0.5, 0.75, 0.975]).T
post_summary.to_csv(SAVE_DIR / 'posterior_summary.csv')

# Diagnostics
diagnostics_dir = SAVE_DIR / 'diagnostics'
written = save_diagnostics(
    diagnostics_dir,
    r2_values=r2_values,
    z_scores=z_scores,
    contractions=contractions,
    param_names=param_names,
    loo_df=loo_prior_df,
    ppc_df=coverage_df,
    training_metadata={
        'n_train': int(theta_train.shape[0]),
        'n_test': int(theta_test.shape[0]),
        'n_params': num_params,
        'n_params_full': num_params_full,
        'n_observables': num_observables,
        'n_raw_sims': NUM_TOTAL_SIMULATIONS,
        'n_posterior_sims': N_POSTERIOR_SIMS,
        'model_version': MODEL_VERSION,
        'scenario': SCENARIO,
        'npe_hidden_features': NPE_HIDDEN_FEATURES,
        'npe_num_transforms': NPE_NUM_TRANSFORMS,
        'npe_num_bins': NPE_NUM_BINS,
        'n_nn_params': n_nn_params,
        'n_epochs': n_epochs,
        'best_val_loss': float(best_val_loss),
        'prcc_tier': PRCC_TIER,
        'prcc_tier_cutoff': TIER_CUTOFFS.get(PRCC_TIER) if PRCC_TIER is not None else None,
    },
)

# Additional LOO outputs
loo_post_df.to_csv(diagnostics_dir / 'loo_posterior_predictive.csv', index=False)
coverage_df.to_csv(diagnostics_dir / 'posterior_predictive_coverage.csv', index=False)
prior_pred_df.to_csv(diagnostics_dir / 'prior_predictive_coverage.csv', index=False)

effective_dof_df = pd.DataFrame([
    {'distribution': 'prior', 'k_eff': k_eff_prior, 'd2': d2_prior, 'chi2_p': chi2_p_prior},
    {'distribution': 'posterior_actual', 'k_eff': k_eff_post, 'd2': d2_post, 'chi2_p': chi2_p_post},
])
effective_dof_df.to_csv(diagnostics_dir / 'effective_dof.csv', index=False)

print(f"  Diagnostics: {diagnostics_dir}/")
for key, path in written.items():
    print(f"    {key}")

print("\n" + "=" * 80)
print("SBI WORKFLOW COMPLETE")
print("=" * 80)
