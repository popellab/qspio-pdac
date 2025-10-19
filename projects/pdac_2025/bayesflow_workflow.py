#!/usr/bin/env python3
"""
BayesFlow Workflow for PDAC QSP Model

This script implements a BayesFlow-based inference workflow for the PDAC QSP model.
BayesFlow uses amortized neural posterior estimation with summary networks for
handling complex, high-dimensional simulation outputs.

The workflow:
1. Creates combined simulator (generates params + runs QSP simulations)
2. Configures data adapter for neural network input
3. Defines inference neural network
4. Creates BayesFlow workflow
5. Trains on simulated data
6. Samples from posterior conditioned on observations

Usage:
    python projects/pdac_2025/bayesflow_workflow.py
"""

# IMPORTANT: Set Keras backend to JAX before any Keras imports
import os
os.environ['KERAS_BACKEND'] = 'jax'

import keras
import sys
import time
from pathlib import Path
import numpy as np
import torch
import bayesflow as bf
import pandas as pd
import matplotlib.pyplot as plt

# Add project root to path before importing project modules
project_root = Path(__file__).parent.parent.parent
sys.path.insert(0, str(project_root))

from metadata.assess_missing_data import assess_missing_data
from metadata.plot_correlation_matrix import plot_correlation_matrix, analyze_correlations
from metadata.qsp_simulator import qsp_simulator, get_observed_data
from metadata.assess_normality import assess_normality, plot_normality_diagnostics
from metadata.posterior_predictive import (
    generate_posterior_predictive_checks,
    generate_posterior_predictive_simulations,
    plot_ppc_histograms,
    plot_posterior_predictive_spaghetti
)
from metadata.gaussian_copula_transform import (
    compute_quantiles,
    transform_to_normal
)
from metadata.posterior_plots import (
    plot_posterior_marginals,
    plot_posterior_pairs
)

# Configuration
MODEL_VERSION = 'baseline_pdac'  # Descriptive version name (bump when model changes)
MODEL_DESCRIPTION = 'PDAC baseline: 35 params, 9 observables, no therapy'
PRIORS_CSV = 'projects/pdac_2025/cache/pdac_sbi_priors.csv'

# PRIORS_CSV = 'projects/pdac_2025/cache/pdac_sbi_priors_testing.csv'
# PRIORS_CSV = 'projects/pdac_2025/cache/pdac_sbi_priors_testing_3_params.csv'
# PRIORS_CSV = 'projects/pdac_2025/cache/pdac_sbi_priors_testing_k_C1_growth_only.csv'
TEST_STATS_CSV = 'projects/pdac_2025/cache/PDAC_baseline_no_treatment_test_statistics_24664d08.csv'
MODEL_SCRIPT = 'immune_oncology_model_PDAC'

# Simulation configuration
NUM_TOTAL_SIMULATIONS = 5000  # Total simulations desired (will reuse from pool if available)
LOCAL_DEBUG = False  # Set to False to run on HPC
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


def split_simulations(data, val_fraction=0.1, test_fraction=0.1, seed=None, filter_nans=True):
    """
    Split simulated data into training, validation, and test sets.

    Args:
        data: Dictionary from workflow.simulate() with arrays for each key
        val_fraction: Fraction of data to use for validation (default: 0.1)
        test_fraction: Fraction of data to use for testing (default: 0.1)
        seed: Random seed for reproducibility
        filter_nans: If True, remove samples with NaNs in sim_data (default: True)

    Returns:
        training_data: Dictionary with training samples
        validation_data: Dictionary with validation samples
        test_data: Dictionary with test samples
    """
    rng = np.random.default_rng(seed)

    # Filter out samples with NaNs in any observable or parameter
    if filter_nans:
        # Get first array to determine sample count
        first_key = list(data.keys())[0]
        n_samples = len(data[first_key])

        # Check for NaNs across all arrays
        has_nan = np.zeros(n_samples, dtype=bool)
        for key, value in data.items():
            if isinstance(value, np.ndarray) and len(value) == n_samples:
                # Check for NaN in this array
                if value.ndim == 2:
                    has_nan |= np.any(np.isnan(value), axis=1)
                else:
                    has_nan |= np.isnan(value)

        valid_indices = np.where(~has_nan)[0]
        n_filtered = np.sum(has_nan)

        if n_filtered > 0:
            print(f"\n  🔍 Filtering NaN samples:")
            print(f"    Removed {n_filtered}/{n_samples} samples ({100*n_filtered/n_samples:.1f}%) with NaNs")
            print(f"    Remaining: {len(valid_indices)} valid samples")

            # Filter all data arrays to keep only valid samples
            filtered_data = {}
            for key, value in data.items():
                if isinstance(value, np.ndarray) and len(value) == n_samples:
                    filtered_data[key] = value[valid_indices]
                else:
                    filtered_data[key] = value
            data = filtered_data

    # Get total number of samples from first key
    first_key = list(data.keys())[0]
    n_total = len(data[first_key])
    n_val = max(1, int(n_total * val_fraction))
    n_test = max(1, int(n_total * test_fraction))
    n_train = n_total - n_val - n_test

    if n_train <= 0:
        raise ValueError(
            f"Not enough samples for train/val/test split. "
            f"Total: {n_total}, Val: {n_val}, Test: {n_test}, Train: {n_train}"
        )

    # Random permutation for shuffling
    indices = rng.permutation(n_total)
    train_idx = indices[:n_train]
    val_idx = indices[n_train:n_train + n_val]
    test_idx = indices[n_train + n_val:]

    # Split each array in the dictionary
    training_data = {}
    validation_data = {}
    test_data = {}

    for key, value in data.items():
        if isinstance(value, np.ndarray):
            training_data[key] = value[train_idx]
            validation_data[key] = value[val_idx]
            test_data[key] = value[test_idx]
        else:
            # If not numpy array, try indexing anyway (works for lists, torch tensors, etc.)
            try:
                training_data[key] = value[train_idx]
                validation_data[key] = value[val_idx]
                test_data[key] = value[test_idx]
            except Exception:
                # If indexing fails, just copy the value to all
                training_data[key] = value
                validation_data[key] = value
                test_data[key] = value

    return training_data, validation_data, test_data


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

# Create QSP simulator
qsp_sim = qsp_simulator(
    test_stats_csv=TEST_STATS_CSV,
    priors_csv=PRIORS_CSV,
    model_script=MODEL_SCRIPT,
    model_version=MODEL_VERSION,
    model_description=MODEL_DESCRIPTION,
    local_debug=LOCAL_DEBUG,
    max_tasks=MAX_TASKS,
    seed=SIMULATION_SEED,  # Use unique seed per run for diverse parameter sampling
    cache_sampling_seed=CACHE_SAMPLING_SEED  # Use fixed seed for reproducible cache sampling
)

# CRITICAL: Verify parameter order matches between workflow and simulator
print("\n🔍 Verifying parameter order consistency...")
print(f"   Workflow param_names (from priors CSV): {len(param_names)} parameters")
print(f"   Simulator param_names: {len(qsp_sim.param_names)} parameters")

if param_names != qsp_sim.param_names:
    print(f"\n   🚨 ERROR: Parameter order mismatch!")
    print(f"   → Workflow and simulator use different parameter orders")
    print(f"   → This will cause posterior samples to be misinterpreted!")

    # Find differences
    for i, (wf_name, sim_name) in enumerate(zip(param_names, qsp_sim.param_names)):
        if wf_name != sim_name:
            print(f"   → Position {i}: workflow='{wf_name}' vs simulator='{sim_name}'")
            if i > 5:
                print(f"   → ... (showing first 5 mismatches)")
                break

    raise ValueError("Parameter order mismatch between workflow and simulator!")
else:
    print(f"   ✅ Parameter order verified: workflow and simulator match")
    print(f"   → First 5 params: {param_names[:5]}")
    print(f"   → Last 2 params: {param_names[-2:]}")

# ============================================================================
# 1. Combined Simulator for BayesFlow
# ============================================================================
def combined_simulator(batch_shape):
    """
    Combined simulator for BayesFlow.

    Generates parameters and runs QSP simulations in a single function.
    This approach is cleaner than SequentialSimulator because:
    - Parameters are generated AFTER determining cache needs
    - No parameter-observable mismatch possible
    - Simpler data flow

    Args:
        batch_shape: Number of simulations to run

    Returns:
        Dict with individual parameter and observable columns:
        - param_names[i]: array of shape (batch_shape, 1) for each parameter
        - observable_names[i]: array of shape (batch_shape, 1) for each observable
    """
    # Call QSP simulator (generates params internally, checks cache, returns actual pairs used)
    params_np, observables_np = qsp_sim(batch_shape)

    # Build return dictionary with individual parameter and observable columns
    # IMPORTANT: Each parameter/observable must be 2D (batch_size, 1) for BayesFlow adapter
    result = {}

    # Add parameter columns
    for i, param_name in enumerate(param_names):
        result[param_name] = params_np[:, i:i+1]  # Keep as 2D column vector (batch_size, 1)

    # Add observable columns (split into individual named observables)
    for i, obs_name in enumerate(observable_names):
        result[obs_name] = observables_np[:, i:i+1]  # Keep as 2D column vector (batch_size, 1)
    # result['tumor_log_growth_rate_0_60d'] = np.exp(result['tumor_log_growth_rate_0_60d'])
    return result

# ============================================================================
# 2. Generate and Split Data FIRST
# ============================================================================
# We need to split data before creating the adapter so we can fit transforms
# on training data only (prevents data leakage)

print("  Simulating data...")
# Call combined_simulator directly (before wrapping in BayesFlow)
sims_and_params = combined_simulator(NUM_TOTAL_SIMULATIONS)

training_data, validation_data, test_data = split_simulations(
    sims_and_params,
    val_fraction=0.1,
    test_fraction=0.1,
    seed=SPLIT_SEED  # Use fixed seed for reproducible splits
)

print(f"\n  Training: {len(training_data[list(training_data.keys())[0]])} samples")
print(f"  Validation: {len(validation_data[list(validation_data.keys())[0]])} samples")
print(f"  Test: {len(test_data[list(test_data.keys())[0]])} samples")

# ============================================================================
# 3. Pre-transform Observables with Gaussian Copula
# ============================================================================
# Compute Gaussian copula quantiles from TRAINING data only
# Then transform all datasets to standard normal (prevents data leakage)
# This is much faster than transforming during each training batch!

print("\n  Computing Gaussian copula quantiles from training observables...")
obs_quantiles = compute_quantiles(training_data, variable_names=observable_names)
print(f"  Quantiles shape: {obs_quantiles.shape}")

print("  Transforming observables to standard normal (Gaussian copula)...")
training_data = transform_to_normal(training_data, observable_names, obs_quantiles)
validation_data = transform_to_normal(validation_data, observable_names, obs_quantiles)
test_data = transform_to_normal(test_data, observable_names, obs_quantiles)
print("  ✓ Observables transformed (all datasets now have normalized observables)")

# Build adapter (observables already normalized, so no copula transform needed!)
adapter = (
    bf.adapters.Adapter()
    .convert_dtype("float64", "float32")  # Convert to float32 for neural nets
    .concatenate(observable_names, into="inference_conditions")  # Combine all observables
    .concatenate(param_names, into="inference_variables")  # Combine all parameters
    .log(["inference_variables"], p1=False)  # Log transform parameters
)

# ============================================================================
# 4. Define Neural Networks
# ============================================================================

# Summary network: extracts informative features from observables
# Helps when observables are low-dimensional relative to parameters
# summary_net = bf.networks.DenseSummary(
#     dense_kwargs={"units": [128, 128, 64], "activation": "relu"},
#     output_dim=32  # Compress to 32 summary features
# )

# Inference network: learns posterior p(theta|x)
# inference_net = bf.networks.ConsistencyModel(total_steps=EPOCHS*BATCHES_PER_EPOCH)
inference_net = bf.networks.FlowMatching()

simulator = bf.simulators.LambdaSimulator(combined_simulator,is_batched=True)
# ============================================================================
# 5. Create BayesFlow Workflow
# ============================================================================
workflow = bf.BasicWorkflow(
    simulator=simulator,
    adapter=adapter,
    inference_network=inference_net,
    standardize="inference_variables"
)

# Debug: Print shapes of training data
print(f"\n  Training data shapes:")
for key, value in training_data.items():
    if isinstance(value, np.ndarray):
        print(f"    {key}: {value.shape}")

# ============================================================================
# Analyze Parameter-Observable Correlations
# ============================================================================
print("\n📊 Analyzing parameter-observable correlations...")

# Plot correlation matrix (RAW DATA - before adapter transformations)
print("\n1️⃣ Raw data (before adapter transformations):")
fig1, ax1, corr_raw = plot_correlation_matrix(
    training_data,
    param_names=param_names,
    observable_names=observable_names,
    method='pearson',
    figsize=(16, 12),
    show=False
)

# ============================================================================
# Assess Normality (AFTER adapter transformations)
# ============================================================================
print("\n🔔 Assessing normality after adapter transformations...")

# Apply adapter to see what the neural network actually sees
training_data_transformed = adapter(training_data)

# Assess normality of transformed data
print("\n2️⃣ Transformed data (after adapter - what the flow sees):")
normality_results = assess_normality(
    training_data_transformed,
    variable_key='inference_variables',  # Check parameters
    alpha=0.05
)

# Visual diagnostics for parameters (top 12)
print("\n  Creating normality diagnostic plots...")
plot_normality_diagnostics(
    training_data_transformed,
    param_names[:12],  # Plot first 12 parameters
    variable_key='inference_variables'
)

# Visual diagnostics for observables
plot_normality_diagnostics(
    training_data_transformed,
    observable_names,  # Plot all observables
    variable_key='inference_conditions'
)

# Early stopping to prevent overfitting
early_stop = keras.callbacks.EarlyStopping(
    monitor='val_loss',
    patience=30,  # More patience for larger network
    restore_best_weights=True,
    verbose=1
)

history = workflow.fit_offline(
    data=training_data,
    epochs=EPOCHS,
    batch_size=BATCH_SIZE,
    validation_data=validation_data,
    callbacks=[early_stop],
    verbose=1
)

f = bf.diagnostics.loss(history)

samples = workflow.sample(num_samples=100,conditions=test_data)

bf.diagnostics.recovery(samples,test_data)

bf.diagnostics.z_score_contraction(samples,test_data)

bf.diagnostics.calibration_ecdf(samples,test_data,difference=True)

obs = get_observed_data(test_stats_csv=TEST_STATS_CSV)
# Transform observed data using same quantiles (consistent with training)
obs = transform_to_normal(obs, observable_names, obs_quantiles)
# Obtain posterior samples
post_samples = workflow.sample(conditions=obs, num_samples=100)

# Plot posterior marginals
print("\n📊 Plotting posterior marginal distributions...")
fig_post, axes_post = plot_posterior_marginals(
    post_samples,
    log_scale=False,
    priors_csv=PRIORS_CSV,
    credible_intervals=[0.95],
    figsize=(16, 12)
)

# Plot posterior pairs for subset of parameters
print("\n📊 Creating pairs plot for selected parameters...")
selected_params = param_names[:6]  # Select first 6 parameters
fig_pairs, axes_pairs = plot_posterior_pairs(
    post_samples,
    param_names_subset=selected_params,
    all_param_names=param_names,  # Needed for combined format
    priors_csv=PRIORS_CSV,
    log_scale=False,
    credible_intervals=[0.95],
    contour_levels=[0.68, 0.95]
)

# ============================================================================
# Posterior Predictive Checks (PPCs)
# ============================================================================
print("\n" + "="*80)
print("POSTERIOR PREDICTIVE CHECKS")
print("="*80)

# Optional: Run diagnostics first (useful for debugging NaN issues)
RUN_PPC_DIAGNOSTICS = True  # Set to True if experiencing NaN issues
CHECK_POSTERIOR_COLLAPSE = True  # Set to True to check for posterior collapse

if CHECK_POSTERIOR_COLLAPSE:
    from metadata.check_posterior_collapse import check_posterior_collapse
    print("\n🔍 Checking for posterior collapse...")
    collapse_result = check_posterior_collapse(
        workflow=workflow,
        observed_data=obs,
        priors_csv=PRIORS_CSV,
        param_names=param_names,
        n_samples=100
    )
    plt.show()

if RUN_PPC_DIAGNOSTICS:
    from metadata.diagnose_ppc_nans import diagnose_posterior_samples
    print("\n🔍 Running posterior predictive diagnostics...")
    diagnose_posterior_samples(
        workflow=workflow,
        observed_data=obs,
        qsp_simulator=qsp_sim,
        n_test=10  # Test with 10 samples
    )

# Generate posterior predictive samples and compute test statistics
ppc_results = generate_posterior_predictive_checks(
    workflow=workflow,
    observed_data=obs,
    qsp_simulator=qsp_sim,
    n_samples=100,  # Number of posterior predictive samples
    seed=2028  # Fixed seed for reproducibility
)

# Visualize PPCs as histograms
print("\n📊 Plotting posterior predictive check histograms...")
fig_ppc, axes_ppc = plot_ppc_histograms(
    ppc_results,
    figsize=(16, 12),
    max_cols=3,
    bins=30,
    show=False,  # Don't show immediately, save first
    save_path='projects/pdac_2025/figures/posterior_predictive_checks.png'
)
plt.show()

# ============================================================================
# Posterior Predictive Simulations (Full Time Series)
# ============================================================================
print("\n" + "="*80)
print("POSTERIOR PREDICTIVE SIMULATIONS")
print("="*80)

# Only run if in HPC mode (requires Parquet storage)
if not LOCAL_DEBUG:
    # Define species of interest for spaghetti plots
    # These are key tumor microenvironment species
    species_of_interest = [
        'V_T_C1',      # Tumor cancer cells
        'V_T_CD8',     # CD8+ T cells in tumor
        'V_T_Treg',    # Regulatory T cells in tumor
        'V_T_MDSC',    # MDSCs in tumor
        'V_T_Mac_M1',  # M1 macrophages in tumor
        'V_T_Mac_M2',  # M2 macrophages in tumor
    ]

    # Generate full posterior predictive simulations
    pp_sim_results = generate_posterior_predictive_simulations(
        workflow=workflow,
        observed_data=obs,
        qsp_simulator=qsp_sim,
        n_samples=50,  # Fewer samples for full time series (can be large)
        species_of_interest=species_of_interest,
        seed=2029  # Fixed seed for reproducibility
    )

    # Visualize as spaghetti plots
    print("\n📊 Plotting posterior predictive trajectories (spaghetti plots)...")
    fig_spaghetti, axes_spaghetti = plot_posterior_predictive_spaghetti(
        pp_sim_results,
        species_to_plot=species_of_interest,
        figsize=(16, 10),
        max_cols=2,
        alpha=0.2,
        show_median=True,
        show_credible=True,
        credible_level=0.95,
        show=False,
        save_path='projects/pdac_2025/figures/posterior_predictive_spaghetti.png'
    )
    plt.show()

else:
    print("\n⚠️  Skipping posterior predictive simulations (HPC mode required)")
    print("   Set LOCAL_DEBUG=False to enable full time series extraction")

print("\n" + "="*80)
print("BAYESFLOW WORKFLOW COMPLETE")
print("="*80)

