#!/usr/bin/env python3
"""
SBI Workflow for PDAC QSP Model — Baseline Scenario (97 Significant Parameters)

Performs simulation-based inference (SBI) using neural posterior estimation (NPE) for the
baseline (no treatment) PDAC scenario. Uses 97 parameters identified as significant by
global sensitivity analysis (PRCC + RF, FDR < 0.05, 1000 permutations) against 31
calibration targets at diagnosis.

Data source: Reuses existing simulation pool (5000 sims, 177 params varied) from the
sensitivity analysis via QSPSimulator with calibration_targets. The 80 non-significant
parameters are marginalized over (their variance is treated as noise in the NPE).
This is conservative — posteriors will be slightly wider than if those 80 were fixed.

Pipeline:
1. Load simulations from pool via QSPSimulator, subset theta to 97 significant params
2. Filter NaNs, split train/test, Gaussian copula + log transform
3. Train NPE to learn p(theta_97 | x_31)
4. Run diagnostics (recovery, z-score contraction, calibration ECDF)
5. Sample posterior conditioned on observed data
6. Plot posterior marginals, check for boundary-piling
7. Misspecification test (MMD)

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

from sbi.inference import NPE

from qsp_hpc import QSPSimulator
from qsp_sbi.data import plot_processed_data_normality
from qsp_sbi.inference import (
    get_observed_data,
    plot_posterior_marginals,
    plot_posterior_pairs,
    plot_posterior_vs_prior_marginals,
    convert_posterior_samples_to_original_space,
    sbi_recovery,
    sbi_z_score_contraction,
    sbi_calibration_ecdf,
    sbi_coverage_check,
    sbi_boundary_piling,
    sbi_mmd_misspecification,
    sbi_prior_predictive_pvalues,
    sbi_loo_predictive_check,
    sbi_posterior_predictive_check,
    sbi_posterior_correlations,
    sbi_learning_curve,
    sbi_seed_stability,
    sbi_dimensionality_sweep,
    save_diagnostics,
)
from qsp_sbi.inference.data_processing import _filter_nans, _split_data, _transform_data
from qsp_sbi.priors import load_prior, transform_lognormal_prior_to_normal

# ============================================================================
# CONFIGURATION
# ============================================================================

# --- Model Configuration (must match surrogate sensitivity to reuse pool) ---
MODEL_VERSION = 'updates_v2'
MODEL_DESCRIPTION = 'PDAC baseline SBI: 97 SA-significant params, 31 calibration targets'
MODEL_SCRIPT = 'immune_oncology_model_PDAC'
SCENARIO = 'baseline_no_treatment'

# --- File Paths ---
FULL_PRIORS_CSV = 'scenarios/pdac_priors.csv'                       # All 177 params
SA97_PRIORS_CSV = 'scenarios/priors/baseline_no_treatment_sa97.csv'  # 97 significant params (SBI prior)
CALIBRATION_TARGETS_DIR = 'calibration_targets/baseline_no_treatment'
SPECIES_UNITS_FILE = 'batch_jobs/input_data/species_units.json'
SIGNIFICANT_PARAMS_CSV = 'results/surrogate_sensitivity/recommended_parameters.csv'

# --- Simulation Configuration ---
NUM_TOTAL_SIMULATIONS = 300  # Will reuse from pool
MAX_TASKS = 40
SEED = 2025
CACHE_SAMPLING_SEED = 2025

# --- Seeds ---
SPLIT_SEED = 2027  # Fixed seed for reproducible train/test splits

# --- Plot Toggles ---
PLOT_NORMALITY_CHECKS = False
PLOT_ALL_PARAMS = False  # If True, plot all 97; if False, plot top 13 from SA

# --- Moderate-Cost Diagnostics (require retraining, ~5-10 min each) ---
RUN_LEARNING_CURVE = True   # Train at 10%-100% fractions, plot R² vs N
RUN_SEED_STABILITY = True   # Retrain with 5 seeds, compare posteriors
RUN_DIMENSIONALITY_SWEEP = True  # Retrain at top-N param subsets, plot R² vs D
SA_RANKING_CSV = 'results/surrogate_sensitivity/aggregate_parameter_ranking.csv'

# --- Output ---
SAVE_DIR = Path('figures/sbi_baseline_sa97')
SAVE_DIR.mkdir(parents=True, exist_ok=True)

print("=" * 80)
print("SBI WORKFLOW: BASELINE SCENARIO — 97 SIGNIFICANT PARAMETERS")
print("=" * 80)

# ============================================================================
# 1. Load Simulations from Pool and Subset Parameters
# ============================================================================
print("\n" + "=" * 80)
print("1. LOADING SIMULATIONS FROM POOL")
print("=" * 80)

# Create QSPSimulator with same config as surrogate sensitivity (to match pool hash)
print(f"\n  Setting up QSPSimulator (scenario: {SCENARIO})...")
sim = QSPSimulator(
    priors_csv=FULL_PRIORS_CSV,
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

# Load simulations from pool
print(f"\n  Loading {NUM_TOTAL_SIMULATIONS} simulations from pool...")
theta_full, x_raw = sim(NUM_TOTAL_SIMULATIONS)
print(f"  Loaded: theta {theta_full.shape}, x {x_raw.shape}")

# Get observable names and medians from the simulator's internal test stats
target_df = sim._test_stats_df.copy()
observable_names = target_df['test_statistic_id'].tolist()
num_observables = len(observable_names)

# Save as summary CSV for observed data loading later
Path('cache').mkdir(exist_ok=True)
summary_csv_path = 'cache/baseline_calibration_targets_summary.csv'
target_df.to_csv(summary_csv_path, index=False)
print(f"  Saved observable summary to {summary_csv_path}")

# Get parameter names from full priors CSV
full_priors_df = pd.read_csv(FULL_PRIORS_CSV)
all_param_names = full_priors_df['name'].tolist()

# Get 97 significant param names (preserving original CSV order)
sa97_priors_df = pd.read_csv(SA97_PRIORS_CSV)
sig_param_names = sa97_priors_df['name'].tolist()
num_params = len(sig_param_names)

# Compute column indices for the 97 significant params in the full 177-column theta
sig_col_indices = [all_param_names.index(name) for name in sig_param_names]
theta = theta_full[:, sig_col_indices]

print(f"  Subsetted theta: {theta_full.shape} -> {theta.shape}")
print(f"  Observables: {num_observables}")
print(f"  Parameters: {num_params} significant (of {len(all_param_names)} total)")

# Replace inf with NaN before filtering
n_inf = np.isinf(x_raw).sum()
if n_inf > 0:
    print(f"  Replacing {n_inf} inf values with NaN")
    x_raw[np.isinf(x_raw)] = np.nan

# ============================================================================
# 2. Process Data (NaN filter, split, transform)
# ============================================================================
print("\n" + "=" * 80)
print("2. PROCESSING DATA")
print("=" * 80)

# Filter NaN rows
theta_clean, x_clean = _filter_nans(theta, x_raw)

# Split train/test
theta_train_np, theta_test_np, x_train_np, x_test_np = _split_data(
    theta_clean, x_clean, test_fraction=0.1, seed=SPLIT_SEED
)

# Save raw training data for coverage checks before transformation
x_train_raw = x_train_np.copy()

# Transform (Gaussian copula on x, log on theta, convert to float32 tensors)
theta_train, x_train, theta_test, x_test, obs_quantiles = _transform_data(
    theta_train_np, x_train_np, theta_test_np, x_test_np
)

print(f"\n  Processed data:")
print(f"    theta_train: {theta_train.shape}, x_train: {x_train.shape}")
print(f"    theta_test:  {theta_test.shape}, x_test:  {x_test.shape}")

# ============================================================================
# 2b. Observed Data Coverage Check
# ============================================================================
print("\n" + "=" * 80)
print("2b. OBSERVED DATA vs TRAINING DATA COVERAGE")
print("=" * 80)
print("  Checking if observed values fall within training simulation range...")
print("  (Values outside range may cause posterior sampling issues)\n")

obs_data = get_observed_data(summary_csv_path, value_column='median')
coverage_df = sbi_coverage_check(x_train_raw, obs_data, observable_names)

for _, row in coverage_df.iterrows():
    status = "OK" if row['in_range'] else "OUT OF RANGE"
    print(f"  {row['observable']}: obs={row['obs_value']:.3g}, "
          f"range=[{row['train_min']:.3g}, {row['train_max']:.3g}], "
          f"z={row['z_score']:+.1f} {status}")

n_out = int((~coverage_df['in_range']).sum())
if n_out > 0:
    print(f"\n  WARNING: {n_out} observables outside training range!")
    for _, row in coverage_df[~coverage_df['in_range']].iterrows():
        print(f"    {row['observable']}: obs={row['obs_value']:.3g} "
              f"vs [{row['train_min']:.3g}, {row['train_max']:.3g}]")
else:
    print(f"\n  All {num_observables} observed values within training data range.")

# ============================================================================
# 2c. Prior Predictive p-values
# ============================================================================
print("\n" + "=" * 80)
print("2c. PRIOR PREDICTIVE P-VALUES")
print("=" * 80)
print("  Per-observable two-sided p-values from prior predictive distribution...")
print("  (Small p-value = observation unlikely under the model prior)\n")

prior_pval_df, fig_prior_pval = sbi_prior_predictive_pvalues(
    x_train_raw, obs_data, observable_names
)
fig_prior_pval.savefig(SAVE_DIR / 'prior_predictive_pvalues.png', dpi=150, bbox_inches='tight')
plt.close(fig_prior_pval)
print(f"  Saved to {SAVE_DIR}/prior_predictive_pvalues.png")

n_sig = int((prior_pval_df['p_value'] < 0.05).sum())
n_warn = int(((prior_pval_df['p_value'] >= 0.05) & (prior_pval_df['p_value'] < 0.10)).sum())
if n_sig > 0:
    print(f"\n  FAILING: {n_sig} observables with p < 0.05:")
    for _, row in prior_pval_df[prior_pval_df['p_value'] < 0.05].iterrows():
        print(f"    {row['observable']}: p={row['p_value']:.4f} ({row['tail']} tail)")
if n_warn > 0:
    print(f"\n  WARNING: {n_warn} observables with 0.05 <= p < 0.10:")
    for _, row in prior_pval_df[(prior_pval_df['p_value'] >= 0.05) & (prior_pval_df['p_value'] < 0.10)].iterrows():
        print(f"    {row['observable']}: p={row['p_value']:.4f} ({row['tail']} tail)")
if n_sig == 0 and n_warn == 0:
    print(f"\n  All {num_observables} observables consistent with prior predictive (p >= 0.10).")

# Prior predictive histograms (same layout as posterior predictive check)
print("  Generating prior predictive histograms...")
obs_arr = np.array([np.squeeze(obs_data[name]) for name in observable_names])
n_cols_pp = min(4, num_observables)
n_rows_pp = int(np.ceil(num_observables / n_cols_pp))
fig_pp_hist, axes_pp = plt.subplots(n_rows_pp, n_cols_pp, figsize=(4 * n_cols_pp, 3 * n_rows_pp))
axes_pp = np.atleast_1d(axes_pp).flatten()
for i, name in enumerate(observable_names):
    ax = axes_pp[i]
    sims = x_train_raw[:, i]
    valid = sims[~np.isnan(sims)]
    if len(valid) > 0:
        ax.hist(valid, bins=30, density=True, alpha=0.7, color='steelblue')
    ax.axvline(obs_arr[i], color='red', linewidth=2, label='Observed')
    p_val = prior_pval_df.loc[prior_pval_df['observable'] == name, 'p_value']
    p_str = f"p={float(p_val.iloc[0]):.3f}" if len(p_val) > 0 else ""
    ax.set_title(f"{name}\n{p_str}", fontsize=7)
    if i == 0:
        ax.legend(fontsize=7)
for i in range(num_observables, len(axes_pp)):
    axes_pp[i].axis('off')
fig_pp_hist.suptitle('Prior Predictive Distributions vs Observed', fontsize=12)
plt.tight_layout()
fig_pp_hist.savefig(SAVE_DIR / 'prior_predictive_histograms.png', dpi=150, bbox_inches='tight')
plt.close(fig_pp_hist)
print(f"  Saved to {SAVE_DIR}/prior_predictive_histograms.png")

# ============================================================================
# 3. Check Normality (Optional)
# ============================================================================
if PLOT_NORMALITY_CHECKS:
    print("\n" + "=" * 80)
    print("3. CHECKING NORMALITY OF PROCESSED DATA")
    print("=" * 80)

    plot_processed_data_normality(
        theta_train, x_train,
        sig_param_names, observable_names,
        max_params=12
    )

# ============================================================================
# 4. Set up SBI Prior and Train NPE
# ============================================================================
print("\n" + "=" * 80)
print("4. SETTING UP SBI INFERENCE")
print("=" * 80)

# Load 97-param prior
print("\n  Loading 97-parameter prior from SA97 priors CSV...")
prior_lognormal = load_prior(SA97_PRIORS_CSV)
prior_normal = transform_lognormal_prior_to_normal(prior_lognormal)
print(f"  Prior: {len(prior_normal.dists)} dimensions (log-Normal space)")

print(f"\n  Training data:")
print(f"    theta: {theta_train.shape} ({num_params}D parameters)")
print(f"    x:     {x_train.shape} ({num_observables}D observables)")

# Train NPE
print("\n" + "=" * 80)
print("5. TRAINING NEURAL POSTERIOR ESTIMATOR")
print("=" * 80)

inference = NPE(prior=prior_normal)
inference = inference.append_simulations(theta_train, x_train)
estimator = inference.train()
posterior = inference.build_posterior()
print(f"  Posterior: {posterior}")

# ============================================================================
# 6. Diagnostics (Recovery, Z-Score Contraction, Calibration)
# ============================================================================
print("\n" + "=" * 80)
print("6. POSTERIOR DIAGNOSTICS (SIMULATION-BASED)")
print("=" * 80)

print("\n  Sampling from posterior (200 samples per test observation)...")
with torch.no_grad():
    samples = posterior.posterior_estimator.sample(
        torch.Size([200]), condition=x_test
    )
print(f"  Samples shape: {samples.shape}")

# Run diagnostics on ALL 97 parameters (numerical results)
print("\n  Computing diagnostics on all parameters...")
fig_recovery_all, _, r2_values = sbi_recovery(
    samples, theta_test, sig_param_names
)
plt.close(fig_recovery_all)

fig_zscore_all, _, z_scores, contractions = sbi_z_score_contraction(
    samples, theta_test, prior_normal, sig_param_names
)
plt.close(fig_zscore_all)

fig_calib_all, _, ranks, ks_stats = sbi_calibration_ecdf(
    samples, theta_test, sig_param_names, difference=True
)
plt.close(fig_calib_all)

# Select parameters to plot (subset for readability)
# Top 13 from sensitivity analysis (union of PRCC top-10 + RF top-10)
TOP_13_NAMES = [
    'k_PDGF_sec', 'k_myCAF_prolif', 'k_C1_growth', 'k_ECM_myCAF_sec',
    'k_K_g', 'k_TGFb_sec_myCAF', 'q_nCD8_P_out', 'q_CD8_T_in',
    'q_nCD8_LN_in', 'N_IL2_CD4', 'k_myCAF_to_iCAF', 'k_cell_clear', 'k_M2_pol'
]
if PLOT_ALL_PARAMS:
    plot_indices = None  # Plot all 97
else:
    plot_indices = [sig_param_names.index(n) for n in TOP_13_NAMES if n in sig_param_names]

# Recovery plot (subset)
print("\n  Creating recovery plot...")
fig_recovery, _ , _ = sbi_recovery(
    samples, theta_test, sig_param_names, param_indices=plot_indices
)
fig_recovery.savefig(SAVE_DIR / 'recovery.png', dpi=150, bbox_inches='tight')
plt.close(fig_recovery)
print(f"  Saved to {SAVE_DIR}/recovery.png")

# Z-score contraction plot (subset)
print("  Creating z-score contraction plot...")
fig_zscore, _, _, _ = sbi_z_score_contraction(
    samples, theta_test, prior_normal, sig_param_names, param_indices=plot_indices
)
fig_zscore.savefig(SAVE_DIR / 'z_score_contraction.png', dpi=150, bbox_inches='tight')
plt.close(fig_zscore)
print(f"  Saved to {SAVE_DIR}/z_score_contraction.png")

# Calibration ECDF plot (subset)
print("  Creating calibration ECDF plot...")
fig_calib, _, _, _ = sbi_calibration_ecdf(
    samples, theta_test, sig_param_names, difference=True, param_indices=plot_indices
)
fig_calib.savefig(SAVE_DIR / 'calibration_ecdf.png', dpi=150, bbox_inches='tight')
plt.close(fig_calib)
print(f"  Saved to {SAVE_DIR}/calibration_ecdf.png")

print("\n  Diagnostics complete")

# ============================================================================
# 7. Load Observed Data and Sample Posterior
# ============================================================================
print("\n" + "=" * 80)
print("7. POSTERIOR CONDITIONED ON OBSERVED DATA")
print("=" * 80)

# Load observed medians from calibration targets
from qsp_sbi.inference.gaussian_copula_transform import transform_to_normal_from_array

obs_original = get_observed_data(summary_csv_path, value_column='median')
obs_values = np.array([np.squeeze(obs_original[name]) for name in observable_names])

# Transform to copula space (same transform as training data)
obs_transformed = transform_to_normal_from_array(obs_values[np.newaxis, :], obs_quantiles)[0]
obs_transformed_tensor = torch.tensor(obs_transformed, dtype=torch.float32).unsqueeze(0)
print(f"  Observed data: {len(observable_names)} observables")

# Sample posterior
print(f"  Sampling 2000 posterior samples conditioned on observed data...")
# post_samples = posterior.sample((2000,), x=obs_transformed_tensor)
with torch.no_grad():
    post_samples = posterior.posterior_estimator.sample(
          torch.Size([2000]),condition=obs_transformed_tensor
      ).squeeze(1)
print(f"  Posterior samples: {post_samples.shape}")

# Convert to original parameter space
post_samples_dict = convert_posterior_samples_to_original_space(post_samples, sig_param_names)

# ============================================================================
# 8. Posterior Visualization
# ============================================================================
print("\n" + "=" * 80)
print("8. POSTERIOR VISUALIZATION")
print("=" * 80)

# Posterior marginals
label = "top 13" if not PLOT_ALL_PARAMS else "all 97"
print(f"\n  Plotting posterior marginals ({label} params)...")
fig_post, axes_post = plot_posterior_marginals(
    post_samples_dict,
    log_transform=True,
    priors_csv=SA97_PRIORS_CSV,
    credible_intervals=[0.95],
    figsize=(20, 16),
    param_indices=plot_indices
)
fig_post.savefig(SAVE_DIR / 'posterior_marginals.png', dpi=150, bbox_inches='tight')
plt.close(fig_post)
print(f"  Saved to {SAVE_DIR}/posterior_marginals.png")

# Posterior vs prior comparison
print(f"  Plotting posterior vs prior comparison ({label} params)...")
fig_vs_prior, axes_vs_prior = plot_posterior_vs_prior_marginals(
    post_samples_dict,
    priors_csv=SA97_PRIORS_CSV,
    param_names=sig_param_names,
    n_prior_samples=5000,
    log_transform=True,
    figsize=(20, 16),
    param_indices=plot_indices
)
fig_vs_prior.savefig(SAVE_DIR / 'posterior_vs_prior.png', dpi=150, bbox_inches='tight')
plt.close(fig_vs_prior)
print(f"  Saved to {SAVE_DIR}/posterior_vs_prior.png")

# Pairs plot (top 6 by SA rank for readability)
print(f"  Creating pairs plot (top 6 params by SA rank)...")
top_6_sa = [n for n in TOP_13_NAMES[:6] if n in sig_param_names]
fig_pairs, axes_pairs = plot_posterior_pairs(
    post_samples_dict,
    param_names_subset=top_6_sa,
    all_param_names=sig_param_names,
    priors_csv=SA97_PRIORS_CSV,
    log_transform=False,
    credible_intervals=[0.95],
    contour_levels=[0.68, 0.95]
)
fig_pairs.savefig(SAVE_DIR / 'posterior_pairs_top6.png', dpi=150, bbox_inches='tight')
plt.close(fig_pairs)
print(f"  Saved to {SAVE_DIR}/posterior_pairs_top6.png")

# ============================================================================
# 9. Boundary-Piling Diagnostic
# ============================================================================
print("\n" + "=" * 80)
print("9. BOUNDARY-PILING DIAGNOSTIC")
print("=" * 80)
print("  Checking if posteriors pile up against prior boundaries...")
print("  (Indicates potential prior misspecification — center too far from truth)\n")

piling_df = sbi_boundary_piling(post_samples_dict, sa97_priors_df)
flagged = piling_df[piling_df['flagged']]

if len(flagged) > 0:
    print(f"  WARNING: {len(flagged)} parameters show boundary piling:")
    for _, row in flagged.iterrows():
        print(f"    {row['parameter']}: {row['fraction']:.0%} of posterior near {row['side']} bound")
    print("\n  Consider: widening priors, re-centering, or checking literature.")
else:
    print("  No boundary piling detected. Prior ranges appear adequate.")

# ============================================================================
# 10. Misspecification Test
# ============================================================================
print("\n" + "=" * 80)
print("10. MISSPECIFICATION TEST")
print("=" * 80)

mmd_results = sbi_mmd_misspecification(obs_transformed_tensor, x_train, inference)
print(f"  MMD misspecification p-value: {mmd_results['p_value']:.4f}")
if mmd_results['misspecified']:
    print("  WARNING: p < 0.05 suggests model misspecification")
    print("  (observed data unlikely under model prior predictive distribution)")
else:
    print("  OK: No significant evidence of misspecification")

# ============================================================================
# 10a. LOO Predictive Check (Misspecification Decomposition)
# ============================================================================
print("\n" + "=" * 80)
print("10a. LOO PREDICTIVE CHECK")
print("=" * 80)
print("  Decomposing Mahalanobis distance to identify which observables")
print("  drive joint misspecification...\n")

loo_df, fig_loo = sbi_loo_predictive_check(
    x_train.numpy() if torch.is_tensor(x_train) else x_train,
    obs_transformed,
    observable_names,
)
fig_loo.savefig(SAVE_DIR / 'loo_predictive.png', dpi=150, bbox_inches='tight')
plt.close(fig_loo)
print(f"  Saved to {SAVE_DIR}/loo_predictive.png")

print(f"\n  Top 5 misspecification drivers:")
for _, row in loo_df.head(5).iterrows():
    print(f"    {row['observable']}: influence = {row['influence']:.1f}")

# ============================================================================
# 10b. Approximate Posterior Predictive Check
# ============================================================================
print("\n" + "=" * 80)
print("10b. APPROXIMATE POSTERIOR PREDICTIVE CHECK")
print("=" * 80)
print("  Using k-NN proxy to approximate posterior predictive distribution...")
print("  (No new simulations required)\n")

ppc_df, fig_ppc = sbi_posterior_predictive_check(
    theta_train, x_train_raw, post_samples, obs_data,
    observable_names, k=10,
)
fig_ppc.savefig(SAVE_DIR / 'posterior_predictive_check.png', dpi=150, bbox_inches='tight')
plt.close(fig_ppc)
print(f"  Saved to {SAVE_DIR}/posterior_predictive_check.png")

n_in_ci = int(ppc_df['obs_in_90ci'].sum())
print(f"\n  {n_in_ci}/{len(ppc_df)} observables within approximate 90% PPC interval")
ppc_failures = ppc_df[~ppc_df['obs_in_90ci']]
if len(ppc_failures) > 0:
    print(f"  Observables outside 90% CI:")
    for _, row in ppc_failures.iterrows():
        print(f"    {row['observable']}: obs={row['obs_value']:.3g}, "
              f"90%CI=[{row['ppc_q05']:.3g}, {row['ppc_q95']:.3g}], "
              f"p={row['ppc_p_value']:.4f}")

# ============================================================================
# 10c. Posterior Correlations
# ============================================================================
print("\n" + "=" * 80)
print("10c. POSTERIOR CORRELATIONS")
print("=" * 80)
print("  Computing pairwise posterior correlations...")

corr_df, corr_strong_pairs, fig_corr = sbi_posterior_correlations(
    post_samples_dict, sig_param_names, threshold=0.5
)
fig_corr.savefig(SAVE_DIR / 'posterior_correlations.png', dpi=150, bbox_inches='tight')
plt.close(fig_corr)
print(f"  Saved to {SAVE_DIR}/posterior_correlations.png")

if len(corr_strong_pairs) > 0:
    print(f"\n  {len(corr_strong_pairs)} parameter pairs with |r| > 0.5:")
    for _, row in corr_strong_pairs.head(10).iterrows():
        print(f"    {row['param_1']} <-> {row['param_2']}: r = {row['correlation']:+.3f}")
else:
    print("\n  No parameter pairs with |r| > 0.5")

# ============================================================================
# 10d. Learning Curve (Optional — requires retraining)
# ============================================================================
learning_curve_df = None
if RUN_LEARNING_CURVE:
    print("\n" + "=" * 80)
    print("10d. LEARNING CURVE (SAMPLE SIZE SCALING)")
    print("=" * 80)
    print("  Retraining NPE at varying fractions of training data...")

    def _train_and_sample(theta_sub, x_sub, seed):
        """Train NPE on subset and sample posterior for test observations."""
        torch.manual_seed(seed)
        inf = NPE(prior=prior_normal)
        inf = inf.append_simulations(theta_sub, x_sub)
        inf.train()
        post = inf.build_posterior()
        with torch.no_grad():
            s = post.posterior_estimator.sample(
                torch.Size([200]), condition=x_test
            )
        return s

    learning_curve_df, fig_lc = sbi_learning_curve(
        theta_train, x_train, theta_test,
        _train_and_sample,
        sig_param_names,
        fractions=(0.1, 0.2, 0.4, 0.6, 0.8, 1.0),
        seed=SPLIT_SEED,
    )
    fig_lc.savefig(SAVE_DIR / 'learning_curve.png', dpi=150, bbox_inches='tight')
    plt.close(fig_lc)
    print(f"  Saved to {SAVE_DIR}/learning_curve.png")

    for _, row in learning_curve_df.iterrows():
        print(f"    N={int(row['n_train']):5d} ({row['fraction']:.0%}): "
              f"median R²={row['r2_median']:.3f}, "
              f"R²>0.5: {int(row['n_r2_above_0.5'])}")
else:
    print("\n  [Skipping learning curve — set RUN_LEARNING_CURVE=True to enable]")

# ============================================================================
# 10e. Seed Stability (Optional — requires retraining)
# ============================================================================
seed_stability_summary_df = None
if RUN_SEED_STABILITY:
    print("\n" + "=" * 80)
    print("10e. SEED STABILITY")
    print("=" * 80)
    print("  Retraining NPE with different random seeds...")

    def _train_and_sample_seed(theta, x, seed):
        """Train NPE with given seed and sample posterior for test observations."""
        torch.manual_seed(seed)
        inf = NPE(prior=prior_normal)
        inf = inf.append_simulations(theta, x)
        inf.train()
        post = inf.build_posterior()
        with torch.no_grad():
            s = post.posterior_estimator.sample(
                torch.Size([200]), condition=x_test
            )
        return s

    stability_df, seed_stability_summary_df, fig_seed = sbi_seed_stability(
        theta_train, x_train, theta_test,
        _train_and_sample_seed,
        sig_param_names,
        seeds=(42, 123, 456, 789, 1234),
    )
    fig_seed.savefig(SAVE_DIR / 'seed_stability.png', dpi=150, bbox_inches='tight')
    plt.close(fig_seed)
    print(f"  Saved to {SAVE_DIR}/seed_stability.png")

    print(f"\n  Median R² std across seeds: "
          f"{seed_stability_summary_df['r2_std'].median():.4f}")
    print(f"  Top 5 most stable parameters:")
    for _, row in seed_stability_summary_df.head(5).iterrows():
        print(f"    {row['parameter']}: R²={row['r2_mean']:.3f} ± {row['r2_std']:.3f}")
else:
    print("\n  [Skipping seed stability — set RUN_SEED_STABILITY=True to enable]")

# ============================================================================
# 10f. Dimensionality Sweep (Optional — requires retraining at each subset)
# ============================================================================
dimensionality_sweep_df = None
if RUN_DIMENSIONALITY_SWEEP:
    print("\n" + "=" * 80)
    print("10f. DIMENSIONALITY SWEEP (PARAMETER SUBSET SCALING)")
    print("=" * 80)
    print("  Retraining NPE with top-N parameters by SA ranking...")

    # Load SA ranking and extract ordered param names
    sa_ranking_df = pd.read_csv(SA_RANKING_CSV).sort_values('rank_prcc')
    sa_ranked_names = sa_ranking_df['parameter'].tolist()
    # Filter to only params present in the active 97
    sa_ranked_names = [n for n in sa_ranked_names if n in sig_param_names]
    print(f"  SA ranking: {len(sa_ranked_names)} params (of {len(sig_param_names)} active)")

    from sbi.utils import MultipleIndependent

    def _train_and_sample_dimswp(theta_sub, x_sub, seed):
        """Train NPE on parameter subset and sample posterior for test observations."""
        n_sub = theta_sub.shape[1]
        # Construct prior matching subset dimensionality
        # Use the top-N indices from the ranked list to select prior distributions
        top_idx = [sig_param_names.index(n) for n in sa_ranked_names[:n_sub]]
        sub_dists = [prior_normal.dists[i] for i in top_idx]
        sub_prior = MultipleIndependent(sub_dists)

        torch.manual_seed(seed)
        inf = NPE(prior=sub_prior)
        if torch.is_tensor(theta_sub):
            inf = inf.append_simulations(theta_sub, x_sub)
        else:
            inf = inf.append_simulations(
                torch.tensor(theta_sub, dtype=torch.float32),
                x_sub if torch.is_tensor(x_sub) else torch.tensor(x_sub, dtype=torch.float32),
            )
        inf.train()
        post = inf.build_posterior()
        # Sample — x_test is full-dimensional (all observables)
        with torch.no_grad():
            s = post.posterior_estimator.sample(
                torch.Size([200]), condition=x_test
            )
        return s

    dimensionality_sweep_df, dim_per_param_df, fig_dim = sbi_dimensionality_sweep(
        theta_train, x_train, theta_test,
        _train_and_sample_dimswp,
        sig_param_names,
        param_ranking=sa_ranked_names,
        subsets=(8, 15, 20, 30, 50),
        seed=SPLIT_SEED,
    )
    fig_dim.savefig(SAVE_DIR / 'dimensionality_sweep.png', dpi=150, bbox_inches='tight')
    plt.close(fig_dim)
    print(f"  Saved to {SAVE_DIR}/dimensionality_sweep.png")

    # Save per-parameter detail
    dim_per_param_df.to_csv(SAVE_DIR / 'diagnostics' / 'dimensionality_sweep_per_param.csv', index=False)

    for _, row in dimensionality_sweep_df.iterrows():
        print(f"    D={int(row['n_params']):3d}: "
              f"median R²={row['r2_median']:.3f}, "
              f"R²>0.5: {int(row['n_r2_above_0.5'])}")

    best = dimensionality_sweep_df.loc[dimensionality_sweep_df['r2_median'].idxmax()]
    print(f"\n  Best median R²={best['r2_median']:.3f} at D={int(best['n_params'])}")
else:
    print("\n  [Skipping dimensionality sweep — set RUN_DIMENSIONALITY_SWEEP=True to enable]")

# ============================================================================
# 10g. PRCC Heatmaps (Parameter-Observable Sensitivity)
# ============================================================================
print("\n" + "=" * 80)
print("10g. PRCC HEATMAPS (PARAMETER-OBSERVABLE SENSITIVITY)")
print("=" * 80)
print("  Generating PRCC heatmaps from surrogate sensitivity analysis...")

import matplotlib
from scipy.cluster.hierarchy import linkage, leaves_list

prcc_matrix = pd.read_csv('results/surrogate_sensitivity/prcc_matrix.csv', index_col=0)

# Focused heatmap: well-recovered params + DC axis
key_params = [
    'pO2_50', 'k_psc_activation_apCAF', 'k_cell_clear', 'k_M2_pol',
    'APC0_T', 'k_Mac_rec', 'k_Treg_death', 'k_ECM_myCAF_sec',
    'f_cDC1', 'k_APC_mat_cDC1', 'k_APC_mat_cDC2',
]
key_params = [p for p in key_params if p in prcc_matrix.index]
prcc_sub = prcc_matrix.loc[key_params]
obs_order = prcc_sub.abs().max().sort_values(ascending=False).index.tolist()
prcc_sub = prcc_sub[obs_order]

fig_hm, ax_hm = plt.subplots(figsize=(18, 6))
cmap = matplotlib.colormaps['RdBu_r']
im = ax_hm.imshow(prcc_sub.values, cmap=cmap, vmin=-1, vmax=1, aspect='auto')
ax_hm.set_xticks(range(len(prcc_sub.columns)))
ax_hm.set_xticklabels(
    [c.replace('_', '\n') for c in prcc_sub.columns], fontsize=7, rotation=45, ha='right'
)
ax_hm.set_yticks(range(len(prcc_sub.index)))
ax_hm.set_yticklabels(prcc_sub.index, fontsize=9)
for i in range(len(prcc_sub.index)):
    for j in range(len(prcc_sub.columns)):
        val = prcc_sub.values[i, j]
        if abs(val) > 0.3:
            color = 'white' if abs(val) > 0.6 else 'black'
            ax_hm.text(j, i, f'{val:.2f}', ha='center', va='center',
                       fontsize=6, color=color, fontweight='bold')
plt.colorbar(im, ax=ax_hm, shrink=0.8, label='PRCC')
ax_hm.set_title('Parameter-Observable PRCC: Well-Recovered Params + DC Axis', fontsize=12)
plt.tight_layout()
fig_hm.savefig(SAVE_DIR / 'prcc_heatmap_key_params.png', dpi=150, bbox_inches='tight')
plt.close(fig_hm)
print(f"  Saved to {SAVE_DIR}/prcc_heatmap_key_params.png")

# Full heatmap: 97 SA-significant params x 31 observables (clustered)
sig_in_prcc = [p for p in sig_param_names if p in prcc_matrix.index]
prcc_full = prcc_matrix.loc[sig_in_prcc]
row_link = linkage(prcc_full.fillna(0).values, method='ward')
col_link = linkage(prcc_full.fillna(0).values.T, method='ward')
prcc_clustered = prcc_full.iloc[leaves_list(row_link), leaves_list(col_link)]

fig_hm2, ax_hm2 = plt.subplots(figsize=(16, 20))
im2 = ax_hm2.imshow(prcc_clustered.values, cmap=cmap, vmin=-1, vmax=1, aspect='auto')
ax_hm2.set_xticks(range(len(prcc_clustered.columns)))
ax_hm2.set_xticklabels(
    [c.replace('_', '\n') for c in prcc_clustered.columns], fontsize=7, rotation=45, ha='right'
)
ax_hm2.set_yticks(range(len(prcc_clustered.index)))
ax_hm2.set_yticklabels(prcc_clustered.index, fontsize=6)
plt.colorbar(im2, ax=ax_hm2, shrink=0.5, label='PRCC')
ax_hm2.set_title('PRCC Matrix: 97 SA-Significant Parameters x 31 Observables (Clustered)', fontsize=12)
plt.tight_layout()
fig_hm2.savefig(SAVE_DIR / 'prcc_heatmap_full.png', dpi=150, bbox_inches='tight')
plt.close(fig_hm2)
print(f"  Saved to {SAVE_DIR}/prcc_heatmap_full.png")

# ============================================================================
# 11. Save Results
# ============================================================================
print("\n" + "=" * 80)
print("11. SAVING RESULTS")
print("=" * 80)

# Save posterior samples
posterior_df = pd.DataFrame(post_samples_dict)
posterior_df.to_csv(SAVE_DIR / 'posterior_samples.csv', index=False)
print(f"  Saved {len(posterior_df)} posterior samples to {SAVE_DIR}/posterior_samples.csv")

# Save posterior summary statistics
post_summary = posterior_df.describe(percentiles=[0.025, 0.25, 0.5, 0.75, 0.975]).T
post_summary.to_csv(SAVE_DIR / 'posterior_summary.csv')
print(f"  Saved posterior summary to {SAVE_DIR}/posterior_summary.csv")

# Save all diagnostics to disk
diagnostics_dir = SAVE_DIR / 'diagnostics'
written = save_diagnostics(
    diagnostics_dir,
    r2_values=r2_values,
    z_scores=z_scores,
    contractions=contractions,
    param_names=sig_param_names,
    ks_stats=ks_stats,
    coverage_df=coverage_df,
    piling_df=piling_df,
    mmd_p_value=mmd_results['p_value'],
    prior_predictive_pval_df=prior_pval_df,
    loo_df=loo_df,
    ppc_df=ppc_df,
    corr_strong_pairs=corr_strong_pairs,
    learning_curve_df=learning_curve_df,
    seed_stability_summary_df=seed_stability_summary_df,
    dimensionality_sweep_df=dimensionality_sweep_df,
    training_metadata={
        'n_train': int(theta_train.shape[0]),
        'n_test': int(theta_test.shape[0]),
        'n_params': num_params,
        'n_observables': num_observables,
        'n_raw_sims': NUM_TOTAL_SIMULATIONS,
        'model_version': MODEL_VERSION,
        'scenario': SCENARIO,
    },
)
print(f"\n  Diagnostics saved to {diagnostics_dir}/:")
for key, path in written.items():
    print(f"    {key}: {path}")

print("\n" + "=" * 80)
print("SBI WORKFLOW COMPLETE")
print("=" * 80)
