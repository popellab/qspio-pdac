#!/usr/bin/env python3
"""
SBI Workflow for PDAC QSP Model

This script implements a simulation-based inference (SBI) workflow for the PDAC QSP model
using neural posterior estimation (NPE). The workflow leverages the `sbi` package for
amortized Bayesian inference on complex simulation-based models.

The workflow:
1. Generates QSP simulations with parameters sampled from priors
2. Preprocesses data (NaN filtering, train/test split, Gaussian copula transform)
3. Trains neural density estimator to learn p(θ|x)
4. Runs diagnostics (recovery, z-score contraction, calibration)
5. Samples from posterior conditioned on observed data
6. Generates posterior predictive checks and simulations

Usage:
    python projects/pdac_2025/sbi_workflow.py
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
LOCAL_TEST_SIMS = 1  # Number of simulations for local testing

# --- Model Configuration ---
MODEL_VERSION = 'baseline_pdac'  # Descriptive version name (bump when model changes)
MODEL_DESCRIPTION = 'PDAC baseline: 35 params, 9 observables, no therapy'
PRIORS_CSV = 'projects/pdac_2025/cache/pdac_sbi_priors.csv'

# PRIORS_CSV = 'projects/pdac_2025/cache/pdac_sbi_priors_testing.csv'
# PRIORS_CSV = 'projects/pdac_2025/cache/pdac_sbi_priors_testing_3_params.csv'
# PRIORS_CSV = 'projects/pdac_2025/cache/pdac_sbi_priors_testing_k_C1_growth_only.csv'
TEST_STATS_CSV = 'projects/pdac_2025/cache/PDAC_baseline_no_treatment_test_statistics_24664d08.csv'
MODEL_SCRIPT = 'immune_oncology_model_PDAC'

# --- Simulation Configuration ---
NUM_TOTAL_SIMULATIONS = 1000  # Total simulations desired (will reuse from pool if available)
MAX_TASKS = 40  # Maximum number of parallel SLURM array tasks (actual may be less if fewer sims needed)

# Seeds for reproducibility
# NOTE: Parameters are now stored with observables in persistent storage (Parquet files).
# The simulator generates parameters internally and caches them alongside observables,
# ensuring parameter-observable pairing is maintained throughout the entire pipeline.
SIMULATION_SEED = int(time.time()) % (2**31)  # Unique seed per run (for diverse parameter generation on HPC)
CACHE_SAMPLING_SEED = 2025  # Fixed seed for reproducible cache sampling
SPLIT_SEED = 2027  # Fixed seed for reproducible train/val/test splits

# Training configuration
BATCH_SIZE = 32
EPOCHS = 500

BATCHES_PER_EPOCH = int(np.ceil(EPOCHS/BATCH_SIZE))

print(f"🎲 Simulation seed: {SIMULATION_SEED} (unique per run, used for parameter generation)")
print(f"🎲 Cache sampling seed: {CACHE_SAMPLING_SEED} (fixed for reproducible cache sampling)")
print(f"🎲 Split seed: {SPLIT_SEED} (fixed for reproducible train/val/test splits)")

# Load parameter names from priors CSV
priors_df = pd.read_csv(PRIORS_CSV)
param_names = priors_df['name'].tolist()
dist_types = priors_df['distribution'].tolist()
dist_param1 = priors_df['dist_param1'].values  # For lognormal: μ (log mean)
dist_param2 = priors_df['dist_param2'].values  # For lognormal: σ (log std)
num_params = len(param_names)

# Load observable names from test statistics CSV
test_stats_df = pd.read_csv(TEST_STATS_CSV)
observable_names = test_stats_df['test_statistic_id'].tolist()
num_observables = len(observable_names)

# ============================================================================
# Quick Local Test (if enabled)
# ============================================================================
if TEST_MODE:
    print("\n" + "="*80)
    print("🧪 RUNNING QUICK LOCAL TEST")
    print("="*80)

    # Sample one parameter set from priors
    print(f"\n📊 Sampling 1 parameter set from priors...")
    np.random.seed(42)  # Fixed seed for reproducible test

    test_params = {}
    for i, (name, dist_type, p1, p2) in enumerate(zip(param_names, dist_types, dist_param1, dist_param2)):
        if dist_type == 'lognormal':
            # For lognormal: p1 = μ (log mean), p2 = σ (log std)
            test_params[name] = np.random.lognormal(mean=p1, sigma=p2)
        else:
            raise ValueError(f"Unsupported distribution type: {dist_type}")

    print(f"   ✓ Sampled parameters:")
    for name, value in list(test_params.items())[:5]:  # Show first 5
        print(f"      {name}: {value:.6e}")
    print(f"      ... ({len(test_params)} total parameters)")

    # Create parameter struct for MATLAB
    import tempfile
    import json

    # Save parameters as JSON for easier MATLAB loading
    with tempfile.NamedTemporaryFile(mode='w', suffix='.json', delete=False) as f:
        temp_params_file = f.name
        json.dump(test_params, f)

    print(f"\n🔬 Running MATLAB simulation locally...")
    print(f"   Model script: {MODEL_SCRIPT}")
    print(f"   Running quick simulation (50 days) with sampled parameters")

    # Run MATLAB simulation
    import subprocess

    # Based on test_GVAX_module.m approach - now with parameter setting
    matlab_cmd = (
        f"addpath('core'); addpath('projects/pdac_2025'); startup; "
        f"fprintf('\\n🔬 Setting up model...\\n'); "
        f"{MODEL_SCRIPT}; "
        # Load and set sampled parameters
        f"fprintf('Setting sampled parameters...\\n'); "
        f"params_json = jsondecode(fileread('{temp_params_file}')); "
        f"param_names = fieldnames(params_json); "
        f"n_set = 0; "
        f"for i = 1:length(param_names), "
        f"  param_obj = sbioselect(model, 'Name', param_names{{i}}, 'Type', 'parameter'); "
        f"  if ~isempty(param_obj), "
        f"    set(param_obj, 'Value', params_json.(param_names{{i}})); "
        f"    n_set = n_set + 1; "
        f"  end; "
        f"end; "
        f"fprintf('Set %d/%d parameters\\n', n_set, length(param_names)); "
        # Continue with simulation
        f"config = getconfigset(model);"
        f"set(config.SolverOptions, 'AbsoluteTolerance', 1e-9);"
        f"set(config.SolverOptions, 'RelativeTolerance', 1e-6);"
        f"fprintf('Establishing initial conditions...\\n'); "
        f"[model, ic_success, ~] = initial_conditions(model); "
        f"if ~ic_success, error('Initial conditions failed'); end; "
        f"fprintf('Running quick simulation (50 days)...\\n'); "
        f"model = simulation_config(model, 'solver', 'sundials', 'time', 0:1:50); "
        f"result = sbiosimulate(model); "
        f"tumor_data = select(result, {{'Name', 'C_total'}}); "
        f"fprintf('\\n✓ Simulation completed successfully\\n'); "
        f"fprintf('Initial tumor: %.2e cells\\n', tumor_data.Data(1)); "
        f"fprintf('Final tumor: %.2e cells\\n', tumor_data.Data(end)); "
        f"fprintf('Change: %.1f%%\\n', (tumor_data.Data(end)/tumor_data.Data(1)-1)*100)"
    )

    try:
        result = subprocess.run(
            ['matlab', '-batch', matlab_cmd],
            capture_output=True,
            text=True,
            timeout=300  # 5 minute timeout
        )

        print("\n--- MATLAB Output ---")
        print(result.stdout)
        if result.stderr:
            print("\n--- MATLAB Errors ---")
            print(result.stderr)

        if result.returncode == 0:
            print("\n✓ Local test completed successfully!")
        else:
            print(f"\n✗ Local test failed with return code: {result.returncode}")

    except subprocess.TimeoutExpired:
        print("\n✗ Simulation timed out after 5 minutes")
    except Exception as e:
        print(f"\n✗ Error running simulation: {e}")
    finally:
        # Clean up temp file
        import os
        if os.path.exists(temp_params_file):
            os.remove(temp_params_file)

    print("\n" + "="*80)
    print("Test complete. Set TEST_MODE = False to run full workflow.")
    print("="*80)

    # Exit after test
    import sys
    sys.exit(0)

# Create QSP simulator
qsp_sim = QSPSimulator(
    test_stats_csv=TEST_STATS_CSV,
    priors_csv=PRIORS_CSV,
    model_script=MODEL_SCRIPT,
    model_version=MODEL_VERSION,
    project_name='pdac_2025',
    model_description=MODEL_DESCRIPTION,
    verbose=True,
    max_tasks=MAX_TASKS,
    seed=SIMULATION_SEED,  # Use unique seed per run for diverse parameter sampling
    cache_sampling_seed=CACHE_SAMPLING_SEED  # Use fixed seed for reproducible cache sampling
)

# ============================================================================
# 1. Generate Processed Data (with splitting and all transformations)
# ============================================================================
theta_train, x_train, theta_test, x_test, obs_quantiles = processed_simulator(
    qsp_simulator=qsp_sim,
    num_simulations=NUM_TOTAL_SIMULATIONS,
    test_fraction=0.1,
    split_seed=SPLIT_SEED
)

# ============================================================================
# 2. Check Normality of Processed Data
# ============================================================================
print("\n" + "="*80)
print("CHECKING NORMALITY OF PROCESSED DATA")
print("="*80)

# Optional: filter which parameters/observables to check
# param_check_indices = range(8)  # Check first 8 parameters
# obs_check_indices = range(6)    # Check first 6 observables
param_check_indices = None  # None = check all (up to max_params)
obs_check_indices = None    # None = check all

plot_processed_data_normality(
    theta_train,
    x_train,
    param_names,
    observable_names,
    max_params=12,
    param_indices=param_check_indices,
    obs_indices=obs_check_indices
)

# ============================================================================
# 3. Set up SBI inference
# ============================================================================
print("\n" + "="*80)
print("SETTING UP SBI INFERENCE")
print("="*80)

# Load the prior (in original LogNormal space)
print("\n📊 Loading prior distributions...")
prior_lognormal = load_prior(PRIORS_CSV)
print(f"   Original prior (LogNormal space): {prior_lognormal}")

# Transform prior to Normal space (for log-transformed parameters)
print("\n🔄 Transforming prior from LogNormal to Normal (for log-space)...")
prior_normal = transform_lognormal_prior_to_normal(prior_lognormal)
print(f"   Transformed prior (Normal space): {prior_normal}")

print("\n✓ Data is preprocessed and ready for SBI:")
print(f"   - theta_train: {theta_train.shape}, x_train: {x_train.shape}")
print(f"   - theta_test: {theta_test.shape}, x_test: {x_test.shape}")
print(f"   - Prior: Transformed to Normal space for log-transformed parameters")

# ============================================================================
# 4. Prior Predictive Checks
# ============================================================================
print("\n" + "="*80)
print("PRIOR PREDICTIVE CHECKS")
print("="*80)

# Load observed data for comparison
print(f"\n📊 Loading observed data...")
obs_original_for_prior_ppc = get_observed_data(TEST_STATS_CSV)

print(f"   ✓ Loaded {len(obs_original_for_prior_ppc)} observed test statistics")

# Generate prior predictive checks (200 samples)
# Note: QSP simulator samples from priors internally and reuses existing simulations
print(f"\n🔮 Generating prior predictive checks (200 samples)...")
prior_ppc_results = generate_prior_predictive_checks(
    observed_data=obs_original_for_prior_ppc,
    qsp_simulator=qsp_sim,
    n_samples=200
)

# Select subset of test statistics to plot (optional)
# test_stat_indices = range(6)  # First 6 test statistics
# test_stat_indices = [0, 2, 4, 6]  # Specific test statistics
test_stat_indices = None  # None = plot all test statistics

# Plot prior PPC histograms
print("\n📊 Plotting prior predictive check histograms...")
fig_prior_ppc, axes_prior_ppc = plot_ppc_histograms(
    prior_ppc_results,
    figsize=(16, 12),
    max_cols=3,
    bins=30,
    log_transform='auto',
    clip_outliers=False,
    title='Prior Predictive Checks',
    test_stat_indices=test_stat_indices
)
fig_prior_ppc.savefig('projects/pdac_2025/figures/prior_predictive_checks.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/prior_predictive_checks.png")
plt.show()

print("\n✓ Prior predictive checks complete")

# ============================================================================
# 5. Train Neural Posterior Estimator
# ============================================================================

inference = NPE(prior=prior_normal)

inference = inference.append_simulations(theta_train, x_train)
estimator = inference.train()

posterior = inference.build_posterior()
print(f"   Posterior: {posterior}")

# ============================================================================
# 6. Sample from Posterior and Run Diagnostics
# ============================================================================
print("\n" + "="*80)
print("POSTERIOR SAMPLING AND DIAGNOSTICS")
print("="*80)

print(f"\n🔮 Sampling from posterior (100 samples per test observation)...")
samples = posterior.sample_batched((100,), x=x_test)
print(f"   Samples shape: {samples.shape}")

# Select subset of parameters to plot (optional)
param_indices = range(8)  # First 8 parameters
# param_indices = [0, 2, 5, 8, 10, 15]  # Or select specific parameters
# param_indices = None  # Or None to plot all parameters

# Recovery plot
print(f"\n📊 Creating recovery plot...")
fig_recovery, axes_recovery = sbi_recovery(
    samples, theta_test, param_names, param_indices=param_indices
)
fig_recovery.savefig('projects/pdac_2025/figures/sbi_recovery.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/sbi_recovery.png")
plt.show()

# Z-score contraction plot
print(f"\n📊 Creating z-score contraction plot...")
fig_zscore, axes_zscore, z_scores, contractions = sbi_z_score_contraction(
    samples, theta_test, prior_normal, param_names, param_indices=param_indices
)
fig_zscore.savefig('projects/pdac_2025/figures/sbi_z_score_contraction.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/sbi_z_score_contraction.png")
plt.show()

# Calibration ECDF plot
print(f"\n📊 Creating calibration ECDF plot...")
fig_calib, axes_calib, ranks = sbi_calibration_ecdf(
    samples, theta_test, param_names, difference=True, param_indices=param_indices
)
fig_calib.savefig('projects/pdac_2025/figures/sbi_calibration_ecdf.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/sbi_calibration_ecdf.png")
plt.show()

print("\n✓ Diagnostics complete")

# ============================================================================
# 7. Load Observed Data and Sample from Posterior
# ============================================================================
print("\n" + "="*80)
print("LOADING OBSERVED DATA AND SAMPLING POSTERIOR")
print("="*80)

# Load and transform observed data
# - obs_original: For PPCs (original space)
# - obs_transformed_tensor: For posterior sampling (copula space)
print(f"\n📊 Loading and transforming observed data...")
obs_original, obs_transformed_tensor = prepare_observed_data(
    test_stats_csv=TEST_STATS_CSV,
    observable_names=observable_names,
    obs_quantiles=obs_quantiles
)
print(f"   ✓ Observed data loaded ({len(observable_names)} observables)")

# Sample from posterior conditioned on transformed observed data
print(f"\n🔮 Sampling from posterior...")
post_samples = posterior.sample((1000,), x=obs_transformed_tensor)
print(f"   ✓ Sampled {post_samples.shape[0]} posterior samples")

# Convert from log space to original parameter space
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
fig_post.savefig('projects/pdac_2025/figures/posterior_marginals.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/posterior_marginals.png")
plt.show()

# Plot posterior vs prior comparison
print("\n📊 Plotting posterior vs prior comparison...")
fig_vs_prior, axes_vs_prior = plot_posterior_vs_prior_marginals(
    post_samples_dict,
    priors_csv=PRIORS_CSV,
    param_names=param_names,
    n_prior_samples=5000,
    log_transform=True,  # Apply log10 transformation to both distributions
    figsize=(16, 12),
    param_indices=param_indices
)
fig_vs_prior.savefig('projects/pdac_2025/figures/posterior_vs_prior_marginals.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/posterior_vs_prior_marginals.png")
plt.show()

# Plot posterior pairs for subset of parameters
print("\n📊 Creating pairs plot for selected parameters...")
# For pairs plot, specify parameter names directly (already has its own filtering)
selected_params = param_names[:6]  # Select first 6 parameters
fig_pairs, axes_pairs = plot_posterior_pairs(
    post_samples_dict,
    param_names_subset=selected_params,
    all_param_names=param_names,  # Needed for combined format
    priors_csv=PRIORS_CSV,
    log_transform=True,
    credible_intervals=[0.95],
    contour_levels=[0.68, 0.95]
)
fig_pairs.savefig('projects/pdac_2025/figures/posterior_pairs.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/posterior_pairs.png")
plt.show()

# ============================================================================
# 8. Posterior Predictive Checks (PPCs)
# ============================================================================
print("\n" + "="*80)
print("POSTERIOR PREDICTIVE CHECKS")
print("="*80)

# Generate PPCs using subset of posterior samples (shared with active subspace analysis)
n_samples_for_analysis = 200  # Used for both PPCs and active subspace
print(f"\n🔮 Generating posterior predictive checks ({n_samples_for_analysis} samples)...")
ppc_samples = {k: v[:n_samples_for_analysis] for k, v in post_samples_dict.items()}
ppc_results = generate_posterior_predictive_checks(
    posterior_samples=ppc_samples,
    observed_data=obs_original,
    qsp_simulator=qsp_sim
)

# Plot PPC histograms
print("\n📊 Plotting posterior predictive check histograms...")
fig_ppc, axes_ppc = plot_ppc_histograms(
    ppc_results,
    figsize=(16, 12),
    max_cols=3,
    bins=30,
    log_transform='auto',  # Automatically detect and transform log-normal statistics
    clip_outliers=False,  # No longer needed with log transform
    test_stat_indices=test_stat_indices  # Use same filtering as prior PPC
)
fig_ppc.savefig('projects/pdac_2025/figures/posterior_predictive_checks.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/posterior_predictive_checks.png")
plt.show()

# Plot prior vs posterior predictive overlay
print("\n📊 Plotting prior vs posterior predictive overlay...")
fig_prior_post_ppc, axes_prior_post_ppc = plot_prior_vs_posterior_predictive(
    prior_ppc_results,
    ppc_results,
    figsize=(16, 12),
    max_cols=3,
    bins=50,
    log_transform='auto',
    test_stat_indices=test_stat_indices
)
fig_prior_post_ppc.savefig('projects/pdac_2025/figures/prior_vs_posterior_predictive.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/prior_vs_posterior_predictive.png")
plt.show()

# ============================================================================
# 9. Posterior Predictive Simulations (Full Time Series)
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

# Generate full time series (50 samples for visualization)
n_full_sims = 50
print(f"\n🔮 Generating posterior predictive simulations ({n_full_sims} samples)...")
pp_samples = {k: v[:n_full_sims] for k, v in post_samples_dict.items()}

pp_sim_results = generate_posterior_predictive_simulations(
    posterior_samples=pp_samples,
    observed_data=obs_original,
    qsp_simulator=qsp_sim,
    species_of_interest=species_of_interest
)

# Plot spaghetti plots
print("\n📊 Plotting posterior predictive trajectories...")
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
fig_spaghetti.savefig('projects/pdac_2025/figures/posterior_predictive_spaghetti.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/posterior_predictive_spaghetti.png")
plt.show()

# ============================================================================
# 10. Active Subspace Analysis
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
    plot_active_inactive_comparison
)

# Create ActiveSubspace from posterior (after training)
print("\n📊 Creating active subspace analyzer...")
posterior_with_default = posterior.set_default_x(obs_transformed_tensor)
active_subspace = ActiveSubspace(posterior_with_default)

# Find active directions
print("🔍 Finding active directions via Hessian analysis...")
eigenvalues, eigenvectors = active_subspace.find_directions(
    posterior_log_prob_as_property=True
)
print(f"   ✓ Found {len(eigenvalues)} eigendirections")

# 1. Eigenvalue decay plot
print("\n📊 Plotting eigenvalue decay...")
fig_eig, ax_eig = plot_eigenvalue_decay(eigenvalues, param_names)
fig_eig.savefig('projects/pdac_2025/figures/active_subspace_eigenvalues.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/active_subspace_eigenvalues.png")
plt.show()

# 2. Parameter weights in active directions
print("\n📊 Plotting parameter weights for active directions...")
# Show top N parameters by absolute weight (None = show all)
max_params_to_show = 15  # Or None for all parameters
fig_weights, axes_weights = plot_active_weights(
    eigenvectors, eigenvalues, param_names,
    n_active=2,
    max_params=max_params_to_show
)
fig_weights.savefig('projects/pdac_2025/figures/active_subspace_weights.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/active_subspace_weights.png")
plt.show()

# Use same subset of posterior samples as PPCs (Section 8)
print(f"\n📊 Using first {n_samples_for_analysis} posterior samples (same as PPCs)...")
post_samples_subset = post_samples[:n_samples_for_analysis]

# 3. 1D active subspace density
print("\n📊 Plotting 1D active subspace density...")
projected_1d = active_subspace.project(post_samples_subset, num_dimensions=1)
fig_1d, axes_1d = plot_1d_active_subspace_density(projected_1d, post_samples_subset, param_names)
fig_1d.savefig('projects/pdac_2025/figures/active_subspace_1d_density.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/active_subspace_1d_density.png")
plt.show()

# 4. 2D active subspace density
print("\n📊 Plotting 2D active subspace density...")
projected_2d = active_subspace.project(post_samples_subset, num_dimensions=2)
fig_2d, ax_2d = plot_2d_active_subspace_density(projected_2d)
fig_2d.savefig('projects/pdac_2025/figures/active_subspace_2d_density.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/active_subspace_2d_density.png")
plt.show()

# # 5. Active vs inactive comparison
# print("\n📊 Comparing active vs inactive subspace projections...")
# fig_comp, axes_comp = plot_active_inactive_comparison(active_subspace, post_samples_subset, n_active=1)
# fig_comp.savefig('projects/pdac_2025/figures/active_subspace_comparison.png', dpi=150, bbox_inches='tight')
# print(f"   ✓ Saved to projects/pdac_2025/figures/active_subspace_comparison.png")
# plt.show()

# 6. Observables vs active subspace
print("\n📊 Analyzing observables vs active subspace...")
print("   Generating observables using posterior samples (with caching)...")

# Extract observables from results
observables_active = ppc_results['predictive_test_stats']
print(f"   ✓ Generated {observables_active.shape[0]} observable vectors (using cached pool)")

# Plot observables vs active subspace (2D)
print("\n📊 Plotting observables vs 2D active subspace...")
fig_obs_2d, axes_obs_2d = plot_observables_vs_active_subspace(
    active_subspace,
    post_samples_subset,
    observables_active,
    observable_names,
    n_active=2
)
fig_obs_2d.savefig('projects/pdac_2025/figures/active_subspace_observables_2d.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/active_subspace_observables_2d.png")
plt.show()

# Plot observables vs active subspace (1D)
print("\n📊 Plotting observables vs 1D active subspace...")
fig_obs_1d, axes_obs_1d = plot_observables_vs_active_subspace(
    active_subspace,
    post_samples_subset,
    observables_active,
    observable_names,
    n_active=1
)
fig_obs_1d.savefig('projects/pdac_2025/figures/active_subspace_observables_1d.png', dpi=150, bbox_inches='tight')
print(f"   ✓ Saved to projects/pdac_2025/figures/active_subspace_observables_1d.png")
plt.show()

print("\n✓ Active subspace analysis complete")

from sbi.diagnostics.misspecification import (
    calc_misspecification_logprob,  # log-prob diagnostic
    calc_misspecification_mmd,  # MMD diagnostic
)

p_val, _ = calc_misspecification_mmd(
    x_obs=obs_transformed_tensor,
    x=x_train,
    inference=inference,
    mode="x_space",
)
p_val
print("\n" + "="*80)
print("SBI WORKFLOW COMPLETE")
print("="*80)

