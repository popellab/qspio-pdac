#!/usr/bin/env python3
"""
Multi-Scenario SBI Workflow for PDAC QSP Model

This script implements simulation-based inference (SBI) for multi-scenario therapy evaluation.
The workflow performs joint parameter inference across multiple treatment protocols (control,
GVAX, GVAX+anti-PD1) by learning p(θ | x_control, x_gvax, x_combo).

Key features:
- Shared parameters across scenarios (same patient, different treatments)
- Joint inference on concatenated observables from all scenarios
- Per-scenario posterior predictive checks
- Full diagnostic suite (recovery, calibration, active subspace)

Usage:
    python projects/pdac_2025/multi_scenario_sbi_workflow.py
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
    generate_prior_predictive_checks,
    generate_posterior_predictive_checks,
    generate_posterior_predictive_simulations,
    plot_ppc_histograms,
    plot_posterior_predictive_spaghetti,
    plot_posterior_marginals,
    plot_posterior_pairs,
    plot_posterior_vs_prior_marginals,
    processed_simulator,
    prepare_observed_data,
    convert_posterior_samples_to_original_space,
    transform_to_normal_from_array,
    sbi_recovery,
    sbi_z_score_contraction,
    sbi_calibration_ecdf
)
from qsp_sbi.priors import load_prior, transform_lognormal_prior_to_normal

# ============================================================================
# CONFIGURATION
# ============================================================================

# --- Test Mode (for quick local testing before HPC runs) ---
TEST_MODE = False  # Set to True for local testing, False for full HPC runs

# --- Model Configuration ---
MODEL_VERSION = 'pdac_multi_scenario_v1'  # Descriptive version name (bump when model changes)
MODEL_DESCRIPTION = 'PDAC multi-scenario: 35 params, scenario-specific observables (control, GVAX, GVAX+anti-PD1)'
PRIORS_CSV = 'projects/pdac_2025/cache/pdac_sbi_priors.csv'

# Scenario-specific test statistics CSVs
# Each scenario can have different observables, time points, or metrics
# CSVs are now in scenarios/test_statistics/ for version control
TEST_STATS_CSVS = {
    'baseline_no_treatment': 'projects/pdac_2025/scenarios/test_statistics/baseline_no_treatment.csv',
    'gvax_standard_regimen': 'projects/pdac_2025/scenarios/test_statistics/gvax_standard_regimen.csv',
    'gvax_anti_pd1_combo': 'projects/pdac_2025/scenarios/test_statistics/gvax_anti_pd1_combo.csv'
}

MODEL_SCRIPT = 'immune_oncology_model_PDAC'

# --- Scenario Configuration ---
# Scenarios match the scenario_id from YAML files in scenarios/
SCENARIOS = ['baseline_no_treatment', 'gvax_standard_regimen', 'gvax_anti_pd1_combo']
NUM_TOTAL_SIMULATIONS = 1000  # Total simulations (same params across all scenarios)
MAX_TASKS = 40  # Maximum number of parallel SLURM array tasks

# Seeds for reproducibility
SIMULATION_SEED = int(time.time()) % (2**31)  # Unique seed per run
CACHE_SAMPLING_SEED = 2025  # Fixed seed for reproducible cache sampling
SPLIT_SEED = 2027  # Fixed seed for reproducible train/val/test splits

# Training configuration
BATCH_SIZE = 32
EPOCHS = 500

print(f"🎲 Simulation seed: {SIMULATION_SEED} (unique per run)")
print(f"🎲 Cache sampling seed: {CACHE_SAMPLING_SEED} (fixed for cache sampling)")
print(f"🎲 Split seed: {SPLIT_SEED} (fixed for train/test splits)")
print(f"📊 Scenarios: {SCENARIOS}")

# Load parameter names
priors_df = pd.read_csv(PRIORS_CSV)
param_names = priors_df['name'].tolist()
num_params = len(param_names)

# Load observable names per scenario (each scenario can have different observables)
observable_names_per_scenario = {}
num_observables_per_scenario = {}
for scenario in SCENARIOS:
    test_stats_df = pd.read_csv(TEST_STATS_CSVS[scenario])
    observable_names_per_scenario[scenario] = test_stats_df['test_statistic_id'].tolist()
    num_observables_per_scenario[scenario] = len(observable_names_per_scenario[scenario])

# Calculate total observables (sum across all scenarios)
num_observables_total = sum(num_observables_per_scenario.values())

print(f"✓ Loaded {num_params} parameters")
print(f"✓ Loaded observables per scenario:")
for scenario in SCENARIOS:
    print(f"   - {scenario}: {num_observables_per_scenario[scenario]} observables")
print(f"✓ Total observables for joint inference: {num_observables_total}")

# ============================================================================
# 0. Create Scenario-Specific Simulators
# ============================================================================
print("\n" + "="*80)
print("CREATING SCENARIO-SPECIFIC SIMULATORS")
print("="*80)

# Create simulator for each scenario (with scenario-specific test stats)
simulators = {}
for scenario in SCENARIOS:
    print(f"\n📊 Creating simulator for scenario: {scenario}")
    print(f"   Test stats CSV: {TEST_STATS_CSVS[scenario]}")
    simulators[scenario] = QSPSimulator(
        test_stats_csv=TEST_STATS_CSVS[scenario],  # Scenario-specific test stats
        priors_csv=PRIORS_CSV,
        model_script=MODEL_SCRIPT,
        model_version=MODEL_VERSION,
        project_name='pdac_2025',
        model_description=MODEL_DESCRIPTION,
        scenario=scenario,
        verbose=True,
        max_tasks=MAX_TASKS,
        seed=SIMULATION_SEED,
        cache_sampling_seed=CACHE_SAMPLING_SEED
    )
    print(f"   ✓ {scenario}: {simulators[scenario]}")

# ============================================================================
# 1. Generate and Process Multi-Scenario Data
# ============================================================================
print("\n" + "="*80)
print("GENERATING MULTI-SCENARIO DATA")
print("="*80)

print(f"\n📊 Generating {NUM_TOTAL_SIMULATIONS} simulations per scenario...")
print("   Note: Same parameter sets will be used across all scenarios")

# Generate data for each scenario separately
scenario_data = {}
for scenario in SCENARIOS:
    print(f"\n🔄 Processing scenario: {scenario}")

    # Use processed_simulator to get transformed data with train/test split
    theta_train, x_train, theta_test, x_test, obs_quantiles = processed_simulator(
        qsp_simulator=simulators[scenario],
        num_simulations=NUM_TOTAL_SIMULATIONS,
        test_fraction=0.1,
        split_seed=SPLIT_SEED
    )

    scenario_data[scenario] = {
        'theta_train': theta_train,
        'x_train': x_train,
        'theta_test': theta_test,
        'x_test': x_test,
        'obs_quantiles': obs_quantiles
    }

    print(f"   ✓ {scenario}: train={x_train.shape}, test={x_test.shape}")

# ============================================================================
# 2. Stack Multi-Scenario Observables (Shared Parameters)
# ============================================================================
print("\n" + "="*80)
print("STACKING MULTI-SCENARIO OBSERVABLES")
print("="*80)

print("\n📊 Concatenating observables from all scenarios...")
print("   Strategy: Same parameters θ, scenario-specific observables")
print("   Joint inference: p(θ | x_control, x_gvax, x_combo)")

# Stack observables horizontally (concatenate features)
# All scenarios should have same train/test split from same seed
x_train_multi = np.concatenate([scenario_data[s]['x_train'] for s in SCENARIOS], axis=1)
x_test_multi = np.concatenate([scenario_data[s]['x_test'] for s in SCENARIOS], axis=1)

# Parameters are the same across scenarios - just use first scenario
theta_train = scenario_data[SCENARIOS[0]]['theta_train']
theta_test = scenario_data[SCENARIOS[0]]['theta_test']

# Store quantiles for each scenario (needed for PPCs later)
obs_quantiles_multi = {s: scenario_data[s]['obs_quantiles'] for s in SCENARIOS}

print(f"   ✓ Multi-scenario training data:")
print(f"      theta_train: {theta_train.shape} (shared across scenarios)")
print(f"      x_train_multi: {x_train_multi.shape} (concatenated: ", end="")
print(" + ".join([f"{num_observables_per_scenario[s]}" for s in SCENARIOS]) + f" = {num_observables_total}D)")
print(f"   ✓ Multi-scenario test data:")
print(f"      theta_test: {theta_test.shape}")
print(f"      x_test_multi: {x_test_multi.shape}")

# ============================================================================
# 3. Check Normality of Processed Data
# ============================================================================
print("\n" + "="*80)
print("CHECKING NORMALITY OF PROCESSED DATA")
print("="*80)

# Check normality for each scenario separately
cumulative_obs_count = 0
for scenario in SCENARIOS:
    print(f"\n📊 Checking normality for scenario: {scenario}")

    # Extract observables for this scenario
    n_obs = num_observables_per_scenario[scenario]
    start_idx = cumulative_obs_count
    end_idx = start_idx + n_obs
    x_train_scenario = x_train_multi[:, start_idx:end_idx]

    # Create scenario-specific observable names for display
    obs_names_scenario = [f"{obs}_{scenario}" for obs in observable_names_per_scenario[scenario]]

    plot_processed_data_normality(
        theta_train,
        x_train_scenario,
        param_names,
        obs_names_scenario,
        max_params=12,
        param_indices=None,  # Check all params
        obs_indices=None     # Check all observables
    )

    cumulative_obs_count += n_obs

# ============================================================================
# 4. Set up SBI inference
# ============================================================================
print("\n" + "="*80)
print("SETTING UP SBI INFERENCE")
print("="*80)

# Load and transform prior
print("\n📊 Loading prior distributions...")
prior_lognormal = load_prior(PRIORS_CSV)
print(f"   Original prior (LogNormal space): {prior_lognormal}")

print("\n🔄 Transforming prior from LogNormal to Normal (for log-space)...")
prior_normal = transform_lognormal_prior_to_normal(prior_lognormal)
print(f"   Transformed prior (Normal space): {prior_normal}")

print("\n✓ Multi-scenario data ready for SBI:")
print(f"   - theta_train: {theta_train.shape}")
print(f"   - x_train_multi: {x_train_multi.shape} (concatenated scenarios)")
print(f"   - theta_test: {theta_test.shape}")
print(f"   - x_test_multi: {x_test_multi.shape}")

# ============================================================================
# 5. Prior Predictive Checks (Per Scenario)
# ============================================================================
print("\n" + "="*80)
print("PRIOR PREDICTIVE CHECKS")
print("="*80)

# Generate prior PPCs for each scenario separately
prior_ppc_results = {}
for scenario in SCENARIOS:
    print(f"\n📊 Generating prior predictive checks for {scenario}...")

    # Load observed data for this scenario (using scenario-specific test stats)
    obs_original = get_observed_data(TEST_STATS_CSVS[scenario])

    # Generate PPCs using scenario-specific simulator
    prior_ppc_results[scenario] = generate_prior_predictive_checks(
        observed_data=obs_original,
        qsp_simulator=simulators[scenario],
        n_samples=200
    )

    # Plot prior PPC histograms
    print(f"📊 Plotting prior PPC for {scenario}...")
    fig_prior, axes_prior = plot_ppc_histograms(
        prior_ppc_results[scenario],
        figsize=(16, 12),
        max_cols=3,
        bins=30,
        log_transform='auto',
        title=f'Prior Predictive Checks - {scenario.upper()}'
    )
    fig_prior.savefig(f'projects/pdac_2025/figures/prior_ppc_{scenario}.png', dpi=150, bbox_inches='tight')
    print(f"   ✓ Saved to projects/pdac_2025/figures/prior_ppc_{scenario}.png")
    plt.close(fig_prior)

print("\n✓ Prior predictive checks complete for all scenarios")

# ============================================================================
# 6. Train Neural Posterior Estimator
# ============================================================================
print("\n" + "="*80)
print("TRAINING NEURAL POSTERIOR ESTIMATOR")
print("="*80)

print("\n🔮 Training NPE on multi-scenario data...")
print(f"   Input: θ ({num_params}D) → x_multi ({num_observables_total}D)")
print(f"   Training samples: {theta_train.shape[0]}")

inference = NPE(prior=prior_normal)
inference = inference.append_simulations(theta_train, x_train_multi)
estimator = inference.train()
posterior = inference.build_posterior()

print(f"✓ Training complete")
print(f"   Posterior: {posterior}")

# ============================================================================
# 7. Sample from Posterior and Run Diagnostics
# ============================================================================
print("\n" + "="*80)
print("POSTERIOR SAMPLING AND DIAGNOSTICS")
print("="*80)

print(f"\n🔮 Sampling from posterior (100 samples per test observation)...")
samples = posterior.sample_batched((100,), x=x_test_multi)
print(f"   Samples shape: {samples.shape}")

# Select subset of parameters to plot
param_indices = range(min(8, num_params))  # First 8 parameters

# Recovery plot
print(f"\n📊 Creating recovery plot...")
fig_recovery, axes_recovery = sbi_recovery(
    samples, theta_test, param_names, param_indices=param_indices
)
fig_recovery.savefig('projects/pdac_2025/figures/multi_scenario_recovery.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/multi_scenario_recovery.png")
plt.close(fig_recovery)

# Z-score contraction plot
print(f"\n📊 Creating z-score contraction plot...")
fig_zscore, axes_zscore, z_scores, contractions = sbi_z_score_contraction(
    samples, theta_test, prior_normal, param_names, param_indices=param_indices
)
fig_zscore.savefig('projects/pdac_2025/figures/multi_scenario_z_score_contraction.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/multi_scenario_z_score_contraction.png")
plt.close(fig_zscore)

# Calibration ECDF plot
print(f"\n📊 Creating calibration ECDF plot...")
fig_calib, axes_calib, ranks = sbi_calibration_ecdf(
    samples, theta_test, param_names, difference=True, param_indices=param_indices
)
fig_calib.savefig('projects/pdac_2025/figures/multi_scenario_calibration_ecdf.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/multi_scenario_calibration_ecdf.png")
plt.close(fig_calib)

print("\n✓ Diagnostics complete")

# ============================================================================
# 8. Load Observed Data and Sample from Posterior
# ============================================================================
print("\n" + "="*80)
print("LOADING OBSERVED DATA AND SAMPLING POSTERIOR")
print("="*80)

# Prepare observed data for each scenario and concatenate
print(f"\n📊 Preparing observed data for all scenarios...")
obs_transformed_list = []
obs_original_dict = {}

for scenario in SCENARIOS:
    obs_orig, obs_trans = prepare_observed_data(
        test_stats_csv=TEST_STATS_CSVS[scenario],  # Scenario-specific test stats
        observable_names=observable_names_per_scenario[scenario],  # Scenario-specific observable names
        obs_quantiles=obs_quantiles_multi[scenario]
    )
    obs_transformed_list.append(obs_trans)
    obs_original_dict[scenario] = obs_orig

# Concatenate transformed observables for all scenarios
obs_transformed_multi = torch.cat(obs_transformed_list, dim=0)
print(f"   ✓ Multi-scenario observed data: {obs_transformed_multi.shape}")

# Sample from posterior conditioned on multi-scenario observations
print(f"\n🔮 Sampling from posterior conditioned on all scenarios...")
post_samples = posterior.sample((1000,), x=obs_transformed_multi)
print(f"   ✓ Sampled {post_samples.shape[0]} posterior samples")

# Convert to original space
post_samples_dict = convert_posterior_samples_to_original_space(post_samples, param_names)

# Plot posterior marginals
print("\n📊 Plotting posterior marginal distributions...")
fig_post, axes_post = plot_posterior_marginals(
    post_samples_dict,
    log_transform=True,
    priors_csv=PRIORS_CSV,
    credible_intervals=[0.95],
    figsize=(16, 12),
    param_indices=param_indices
)
fig_post.savefig('projects/pdac_2025/figures/multi_scenario_posterior_marginals.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/multi_scenario_posterior_marginals.png")
plt.close(fig_post)

# Plot posterior vs prior comparison
print("\n📊 Plotting posterior vs prior comparison...")
fig_vs_prior, axes_vs_prior = plot_posterior_vs_prior_marginals(
    post_samples_dict,
    priors_csv=PRIORS_CSV,
    param_names=param_names,
    n_prior_samples=5000,
    log_transform=True,
    figsize=(16, 12),
    param_indices=param_indices
)
fig_vs_prior.savefig('projects/pdac_2025/figures/multi_scenario_posterior_vs_prior.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/multi_scenario_posterior_vs_prior.png")
plt.close(fig_vs_prior)

# Plot posterior pairs
print("\n📊 Creating pairs plot for selected parameters...")
selected_params = param_names[:6]  # First 6 parameters
fig_pairs, axes_pairs = plot_posterior_pairs(
    post_samples_dict,
    param_names_subset=selected_params,
    all_param_names=param_names,
    priors_csv=PRIORS_CSV,
    log_transform=True,
    credible_intervals=[0.95],
    contour_levels=[0.68, 0.95]
)
fig_pairs.savefig('projects/pdac_2025/figures/multi_scenario_posterior_pairs.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/multi_scenario_posterior_pairs.png")
plt.close(fig_pairs)

# ============================================================================
# 9. Posterior Predictive Checks (Per Scenario)
# ============================================================================
print("\n" + "="*80)
print("POSTERIOR PREDICTIVE CHECKS")
print("="*80)

# Generate PPCs for each scenario separately
n_samples_for_analysis = 200
ppc_samples = {k: v[:n_samples_for_analysis] for k, v in post_samples_dict.items()}
ppc_results_all = {}

for scenario in SCENARIOS:
    print(f"\n🔮 Generating posterior predictive checks for {scenario} ({n_samples_for_analysis} samples)...")

    ppc_results_all[scenario] = generate_posterior_predictive_checks(
        posterior_samples=ppc_samples,
        observed_data=obs_original_dict[scenario],
        qsp_simulator=simulators[scenario]
    )

    # Plot PPC histograms
    print(f"📊 Plotting posterior PPC for {scenario}...")
    fig_ppc, axes_ppc = plot_ppc_histograms(
        ppc_results_all[scenario],
        figsize=(16, 12),
        max_cols=3,
        bins=30,
        log_transform='auto',
        title=f'Posterior Predictive Checks - {scenario.upper()}'
    )
    fig_ppc.savefig(f'projects/pdac_2025/figures/posterior_ppc_{scenario}.png', dpi=150, bbox_inches='tight')
    print(f"   ✓ Saved to projects/pdac_2025/figures/posterior_ppc_{scenario}.png")
    plt.close(fig_ppc)

print("\n✓ Posterior predictive checks complete for all scenarios")

# ============================================================================
# 10. Posterior Predictive Simulations (Per Scenario)
# ============================================================================
print("\n" + "="*80)
print("POSTERIOR PREDICTIVE SIMULATIONS")
print("="*80)

# Species to plot
species_of_interest = [
    'V_T_C1',      # Tumor cancer cells
    'V_T_CD8',     # CD8+ T cells in tumor
    'V_T_Treg',    # Regulatory T cells in tumor
    'V_T_MDSC',    # MDSCs in tumor
    'V_T_Mac_M1',  # M1 macrophages in tumor
    'V_T_Mac_M2',  # M2 macrophages in tumor
]

# Generate spaghetti plots for each scenario
n_full_sims = 50
pp_samples = {k: v[:n_full_sims] for k, v in post_samples_dict.items()}

for scenario in SCENARIOS:
    print(f"\n🔮 Generating posterior predictive simulations for {scenario} ({n_full_sims} samples)...")

    pp_sim_results = generate_posterior_predictive_simulations(
        posterior_samples=pp_samples,
        observed_data=obs_original_dict[scenario],
        qsp_simulator=simulators[scenario],
        species_of_interest=species_of_interest
    )

    # Plot spaghetti plots
    print(f"📊 Plotting posterior predictive trajectories for {scenario}...")
    fig_spaghetti, axes_spaghetti = plot_posterior_predictive_spaghetti(
        pp_sim_results,
        species_to_plot=species_of_interest,
        figsize=(16, 10),
        max_cols=2,
        alpha=0.2,
        show_median=True,
        show_credible=True,
        credible_level=0.95
    )
    fig_spaghetti.suptitle(f'Posterior Predictive Simulations - {scenario.upper()}', fontsize=16, y=1.002)
    fig_spaghetti.savefig(f'projects/pdac_2025/figures/posterior_spaghetti_{scenario}.png', dpi=150, bbox_inches='tight')
    print(f"   ✓ Saved to projects/pdac_2025/figures/posterior_spaghetti_{scenario}.png")
    plt.close(fig_spaghetti)

print("\n✓ Posterior predictive simulations complete for all scenarios")

# ============================================================================
# 11. Active Subspace Analysis
# ============================================================================
print("\n" + "="*80)
print("ACTIVE SUBSPACE ANALYSIS")
print("="*80)

from sbi.analysis import ActiveSubspace
from qsp_sbi.inference import (
    plot_eigenvalue_decay,
    plot_active_weights,
    plot_1d_active_subspace_density,
    plot_2d_active_subspace_density,
    plot_observables_vs_active_subspace,
)

# Create ActiveSubspace from posterior
print("\n📊 Creating active subspace analyzer...")
posterior_with_default = posterior.set_default_x(obs_transformed_multi)
active_subspace = ActiveSubspace(posterior_with_default)

# Find active directions
print("🔍 Finding active directions via Hessian analysis...")
eigenvalues, eigenvectors = active_subspace.find_directions(
    posterior_log_prob_as_property=True
)
print(f"   ✓ Found {len(eigenvalues)} eigendirections")

# Eigenvalue decay plot
print("\n📊 Plotting eigenvalue decay...")
fig_eig, ax_eig = plot_eigenvalue_decay(eigenvalues, param_names)
fig_eig.savefig('projects/pdac_2025/figures/multi_scenario_active_eigenvalues.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/multi_scenario_active_eigenvalues.png")
plt.close(fig_eig)

# Parameter weights in active directions
print("\n📊 Plotting parameter weights for active directions...")
max_params_to_show = 15
fig_weights, axes_weights = plot_active_weights(
    eigenvectors, eigenvalues, param_names,
    n_active=2,
    max_params=max_params_to_show
)
fig_weights.savefig('projects/pdac_2025/figures/multi_scenario_active_weights.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/multi_scenario_active_weights.png")
plt.close(fig_weights)

# Use subset of posterior samples
post_samples_subset = post_samples[:n_samples_for_analysis]

# 1D active subspace density
print("\n📊 Plotting 1D active subspace density...")
projected_1d = active_subspace.project(post_samples_subset, num_dimensions=1)
fig_1d, axes_1d = plot_1d_active_subspace_density(projected_1d, post_samples_subset, param_names)
fig_1d.savefig('projects/pdac_2025/figures/multi_scenario_active_1d.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/multi_scenario_active_1d.png")
plt.close(fig_1d)

# 2D active subspace density
print("\n📊 Plotting 2D active subspace density...")
projected_2d = active_subspace.project(post_samples_subset, num_dimensions=2)
fig_2d, ax_2d = plot_2d_active_subspace_density(projected_2d)
fig_2d.savefig('projects/pdac_2025/figures/multi_scenario_active_2d.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/multi_scenario_active_2d.png")
plt.close(fig_2d)

# Observables vs active subspace (using one scenario's PPCs)
print("\n📊 Analyzing observables vs active subspace...")
scenario_for_active = SCENARIOS[0]  # Use first scenario for active subspace analysis
observables_active = ppc_results_all[scenario_for_active]['predictive_test_stats']

# Plot observables vs 2D active subspace
print(f"\n📊 Plotting observables vs 2D active subspace (using {scenario_for_active})...")
fig_obs_2d, axes_obs_2d = plot_observables_vs_active_subspace(
    active_subspace,
    post_samples_subset,
    observables_active,
    observable_names_per_scenario[scenario_for_active],  # Use scenario-specific observable names
    n_active=2
)
fig_obs_2d.savefig('projects/pdac_2025/figures/multi_scenario_active_obs_2d.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/multi_scenario_active_obs_2d.png")
plt.close(fig_obs_2d)

# Plot observables vs 1D active subspace
print(f"\n📊 Plotting observables vs 1D active subspace (using {scenario_for_active})...")
fig_obs_1d, axes_obs_1d = plot_observables_vs_active_subspace(
    active_subspace,
    post_samples_subset,
    observables_active,
    observable_names_per_scenario[scenario_for_active],  # Use scenario-specific observable names
    n_active=1
)
fig_obs_1d.savefig('projects/pdac_2025/figures/multi_scenario_active_obs_1d.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/multi_scenario_active_obs_1d.png")
plt.close(fig_obs_1d)

print("\n✓ Active subspace analysis complete")

print("\n" + "="*80)
print("MULTI-SCENARIO SBI WORKFLOW COMPLETE")
print("="*80)
print(f"\n✓ Successfully trained multi-scenario posterior:")
print(f"   - Parameters: {num_params}D (shared across scenarios)")
print(f"   - Observables: {num_observables_total}D total (scenario-specific)")
for scenario in SCENARIOS:
    print(f"      • {scenario}: {num_observables_per_scenario[scenario]} observables")
print(f"   - Scenarios: {', '.join(SCENARIOS)}")
print(f"   - Training samples: {theta_train.shape[0]}")
print(f"\n✓ Generated outputs:")
print(f"   - Diagnostics: recovery, z-score contraction, calibration")
print(f"   - Posterior analysis: marginals, pairs, vs prior")
print(f"   - Predictive checks: prior and posterior (per scenario)")
print(f"   - Simulations: spaghetti plots (per scenario)")
print(f"   - Active subspace: eigenvalues, weights, densities")
print(f"\n📁 All figures saved to: projects/pdac_2025/figures/multi_scenario_*.png")
