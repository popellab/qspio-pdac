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
from metadata.assess_normality import assess_normality, plot_normality_diagnostics, plot_pairwise_normality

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
    result['tumor_log_growth_rate_0_60d'] = np.exp(result['tumor_log_growth_rate_0_60d'])
    return result

# Create BayesFlow simulator
simulator = bf.simulators.LambdaSimulator(combined_simulator, is_batched=True)

# ============================================================================
# 2. Configure Data Adapter
# ============================================================================
# Adapter transforms data between simulator output and neural network input
# BayesFlow 2.0 uses specific naming conventions:
# - summary_variables: data to be summarized by summary network
# - inference_variables: parameters to infer

adapter = (
    bf.adapters.Adapter()
    .convert_dtype("float64", "float32")  # Convert to float32 for neural nets
    .concatenate(observable_names, into="inference_conditions")  # Combine all observables
    .concatenate(param_names, into="inference_variables")  # Combine all parameters
    .log(["inference_variables", "inference_conditions"], p1=False)  # Log transform with +1 offset
)
# training_data['sim_data'][101,:]
# ad = adapter(training_data)
# np.where(np.isnan(ad['inference_conditions']))
# sum(ad['mask_sim_data'] != 1)
# ============================================================================
# 3. Define Neural Networks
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


# ============================================================================
# 4. Create BayesFlow Workflow
# ============================================================================
workflow = bf.BasicWorkflow(
    simulator=simulator,
    adapter=adapter,
    inference_network=inference_net,
    standardize="inference_variables"
)

# Generate training data (may reuse from pool)
print("  Simulating data...")
sims_and_params = workflow.simulate(NUM_TOTAL_SIMULATIONS)

training_data, validation_data, test_data = split_simulations(
    sims_and_params,
    val_fraction=0.1,
    test_fraction=0.1,
    seed=SPLIT_SEED  # Use fixed seed for reproducible splits
)

print(f"\n  Training: {len(training_data[list(training_data.keys())[0]])} samples")
print(f"  Validation: {len(validation_data[list(validation_data.keys())[0]])} samples")
print(f"  Test: {len(test_data[list(test_data.keys())[0]])} samples")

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

# Pairwise plots to check joint normality (subset of variables)
print("\n  Creating pairwise plots (checking joint normality)...")
plot_pairwise_normality(
    training_data_transformed,
    param_names[:6] + observable_names[:3]  # 6 params + 3 obs = 9 total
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
# Obtain 1000 posterior samples
post_samples = workflow.sample(conditions=obs, num_samples=100)


def plot_posterior_marginals(
    samples_dict,
    param_names=None,
    priors_csv=None,
    true_values=None,
    figsize=(16, 12),
    max_cols=4,
    bins=50,
    log_scale=False,
    credible_intervals=None,
    show=True
):
    """
    Plot marginal distributions for each parameter from posterior samples.

    Args:
        samples_dict: Dictionary from workflow.sample() containing posterior samples
        param_names: Optional list of parameter names (auto-extracted if None)
        priors_csv: Optional path to priors CSV for extracting units
        true_values: Optional dict or array of true parameter values to overlay
        figsize: Figure size in inches (width, height)
        max_cols: Maximum number of columns in subplot grid
        bins: Number of bins for histograms
        log_scale: If True, use log scale for x-axis (default: False)
        credible_intervals: List of credible interval levels to show as shaded regions
                           (e.g., [0.5, 0.95] for 50% and 95% CIs). None for no intervals.
        show: If True, display the plot

    Returns:
        fig, axes: Matplotlib figure and axes objects
    """
    # Load units from priors CSV if provided
    units_dict = {}
    if priors_csv is not None:
        priors_df = pd.read_csv(priors_csv)
        if 'units' in priors_df.columns:
            units_dict = dict(zip(priors_df['name'], priors_df['units']))
    # Extract parameter samples (unstandardized)
    if 'inference_variables' in samples_dict:
        # Combined format: (num_samples, num_params)
        param_samples = samples_dict['inference_variables']
        # If param_names not provided, use generic names
        if param_names is None:
            param_names = [f'param_{i}' for i in range(param_samples.shape[1])]
    else:
        # Individual parameter format - extract param names from keys
        if param_names is None:
            # Get all keys that look like parameter names (not special keys)
            special_keys = {'inference_variables', 'inference_conditions', 'summary_variables'}
            param_names = [k for k in samples_dict.keys() if k not in special_keys]

        # Stack parameter arrays and ensure 2D shape (num_samples, num_params)
        param_arrays = []
        for name in param_names:
            arr = samples_dict[name]
            # Flatten to 1D if needed (removes extra dimensions)
            if arr.ndim > 1:
                arr = arr.flatten()
            param_arrays.append(arr)
        param_samples = np.column_stack(param_arrays)

    n_params = len(param_names)
    n_cols = min(max_cols, n_params)
    n_rows = int(np.ceil(n_params / n_cols))

    fig, axes = plt.subplots(n_rows, n_cols, figsize=figsize)
    if n_rows == 1 and n_cols == 1:
        axes = np.array([[axes]])
    elif n_rows == 1:
        axes = axes.reshape(1, -1)
    elif n_cols == 1:
        axes = axes.reshape(-1, 1)

    for idx, param_name in enumerate(param_names):
        row = idx // n_cols
        col = idx % n_cols
        ax = axes[row, col]

        # Get samples for this parameter
        param_vals = param_samples[:, idx]

        # Plot credible intervals as shaded regions (behind histogram)
        if credible_intervals is not None:
            # Sort intervals from widest to narrowest for proper layering
            sorted_cis = sorted(credible_intervals, reverse=True)
            for ci_level in sorted_cis:
                # Compute equal-tailed credible interval
                lower_percentile = (1 - ci_level) / 2 * 100
                upper_percentile = (1 - (1 - ci_level) / 2) * 100
                ci_lower = np.percentile(param_vals, lower_percentile)
                ci_upper = np.percentile(param_vals, upper_percentile)

                # Shade the region with opacity based on CI level
                # Wider intervals get lighter shading
                alpha = 0.15 + (ci_level - min(sorted_cis)) / (max(sorted_cis) - min(sorted_cis) + 0.01) * 0.15
                ax.axvspan(ci_lower, ci_upper, alpha=alpha, color='gray')

        # Create appropriate bins based on scale
        if log_scale:
            # Use logarithmically-spaced bins for log scale
            # Avoid issues with zero or negative values
            param_vals_pos = param_vals[param_vals > 0]
            if len(param_vals_pos) > 0:
                bin_edges = np.logspace(np.log10(param_vals_pos.min()),
                                       np.log10(param_vals_pos.max()),
                                       bins + 1)
            else:
                bin_edges = bins
        else:
            # Use linear bins for linear scale
            bin_edges = bins

        # Plot histogram
        ax.hist(param_vals, bins=bin_edges, density=True, alpha=0.6,
                color='steelblue', edgecolor='black', linewidth=0.5)

        # Add KDE
        from scipy.stats import gaussian_kde
        kde = gaussian_kde(param_vals)
        x_range = np.linspace(param_vals.min(), param_vals.max(), 200)
        ax.plot(x_range, kde(x_range), 'r-', linewidth=2)

        # Add mean and median lines with values in legend
        mean_val = np.mean(param_vals)
        median_val = np.median(param_vals)
        ax.axvline(mean_val, color='orange', linestyle='-', linewidth=2,
                  label=f'Mean ({mean_val:.1e})')
        ax.axvline(median_val, color='purple', linestyle='--', linewidth=2,
                  label=f'Median ({median_val:.1e})')

        # Add true value if provided
        if true_values is not None:
            if isinstance(true_values, dict) and param_name in true_values:
                true_val = true_values[param_name]
            elif isinstance(true_values, (np.ndarray, list)) and idx < len(true_values):
                true_val = true_values[idx]
            else:
                true_val = None

            if true_val is not None:
                ax.axvline(true_val, color='green', linestyle='--',
                          linewidth=2, label=f'True ({true_val:.1e})')

        # Formatting with units
        units = units_dict.get(param_name, '')
        xlabel = f'{param_name} ({units})' if units else param_name
        ax.set_xlabel(xlabel, fontsize=11, fontweight='bold')
        ax.set_yticks([])

        # Apply log scale if requested
        if log_scale:
            ax.set_xscale('log')
        else:
            # Format x-axis ticks in scientific notation with 2 decimal places
            from matplotlib.ticker import ScalarFormatter
            formatter = ScalarFormatter(useMathText=True)
            formatter.set_scientific(True)
            formatter.set_powerlimits((-2, 2))  # Use scientific notation outside this range
            ax.xaxis.set_major_formatter(formatter)
            ax.ticklabel_format(style='sci', axis='x', scilimits=(-2, 2), useMathText=True)

            # Reduce number of x-axis ticks to prevent crowding
            ax.locator_params(axis='x', nbins=5)

        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8)

    # Hide unused subplots
    for idx in range(n_params, n_rows * n_cols):
        row = idx // n_cols
        col = idx % n_cols
        axes[row, col].set_visible(False)

    plt.tight_layout()

    if show:
        plt.show()

    return fig, axes


def plot_posterior_pairs(
    samples_dict,
    param_names_subset,
    priors_csv=None,
    true_values=None,
    bins=30,
    log_scale=False,
    credible_intervals=None,
    contour_levels=[0.68, 0.95],
    figsize=None,
    show=True
):
    """
    Create a pairs plot (corner plot) for posterior samples.

    Args:
        samples_dict: Dictionary from workflow.sample() containing posterior samples
        param_names_subset: List of parameter names to include in pairs plot
        priors_csv: Optional path to priors CSV for extracting units
        true_values: Optional dict or array of true parameter values to overlay
        bins: Number of bins for histograms (default: 30)
        log_scale: If True, use log scale for axes (default: False)
        credible_intervals: List of credible interval levels for diagonal plots
        contour_levels: List of probability levels for contours (default: [0.68, 0.95])
        figsize: Figure size in inches. If None, auto-sized based on number of params
        show: If True, display the plot

    Returns:
        fig, axes: Matplotlib figure and axes objects
    """
    from scipy.stats import gaussian_kde

    # Load units from priors CSV if provided
    units_dict = {}
    if priors_csv is not None:
        priors_df = pd.read_csv(priors_csv)
        if 'units' in priors_df.columns:
            units_dict = dict(zip(priors_df['name'], priors_df['units']))

    # Extract parameter samples
    if 'inference_variables' in samples_dict:
        # Combined format - need to match param names
        # This is tricky, assume param_names_subset is in order
        all_param_names = param_names  # From global scope
        indices = [all_param_names.index(name) for name in param_names_subset]
        param_samples = samples_dict['inference_variables'][:, indices]
    else:
        # Individual parameter format
        param_arrays = []
        for name in param_names_subset:
            arr = samples_dict[name]
            if arr.ndim > 1:
                arr = arr.flatten()
            param_arrays.append(arr)
        param_samples = np.column_stack(param_arrays)

    n_params = len(param_names_subset)

    # Auto-size figure if not provided
    if figsize is None:
        size = max(10, n_params * 2.5)
        figsize = (size, size)

    # Create figure with subplots
    fig, axes = plt.subplots(n_params, n_params, figsize=figsize)

    # Ensure axes is 2D
    if n_params == 1:
        axes = np.array([[axes]])

    for i in range(n_params):
        for j in range(n_params):
            ax = axes[i, j]

            if i == j:
                # Diagonal: marginal distribution
                param_vals = param_samples[:, i]

                # Plot credible intervals
                if credible_intervals is not None:
                    sorted_cis = sorted(credible_intervals, reverse=True)
                    for ci_level in sorted_cis:
                        lower_percentile = (1 - ci_level) / 2 * 100
                        upper_percentile = (1 - (1 - ci_level) / 2) * 100
                        ci_lower = np.percentile(param_vals, lower_percentile)
                        ci_upper = np.percentile(param_vals, upper_percentile)
                        alpha = 0.15 + (ci_level - min(sorted_cis)) / (max(sorted_cis) - min(sorted_cis) + 0.01) * 0.15
                        ax.axvspan(ci_lower, ci_upper, alpha=alpha, color='gray')

                # Create bins
                if log_scale:
                    param_vals_pos = param_vals[param_vals > 0]
                    if len(param_vals_pos) > 0:
                        bin_edges = np.logspace(np.log10(param_vals_pos.min()),
                                               np.log10(param_vals_pos.max()),
                                               bins + 1)
                    else:
                        bin_edges = bins
                else:
                    bin_edges = bins

                # Histogram
                ax.hist(param_vals, bins=bin_edges, density=True, alpha=0.6,
                       color='steelblue', edgecolor='black', linewidth=0.5)

                # KDE
                kde = gaussian_kde(param_vals)
                x_range = np.linspace(param_vals.min(), param_vals.max(), 200)
                ax.plot(x_range, kde(x_range), 'r-', linewidth=2)

                # Mean and median
                mean_val = np.mean(param_vals)
                median_val = np.median(param_vals)
                ax.axvline(mean_val, color='orange', linestyle='-', linewidth=2)
                ax.axvline(median_val, color='purple', linestyle='--', linewidth=2)

                ax.set_yticks([])

            elif i > j:
                # Lower triangle: scatter only
                x_vals = param_samples[:, j]
                y_vals = param_samples[:, i]

                # Scatter plot (subset of points for clarity, darker)
                n_scatter = min(500, len(x_vals))
                indices = np.random.choice(len(x_vals), n_scatter, replace=False)
                ax.scatter(x_vals[indices], y_vals[indices], alpha=0.5, s=10, color='steelblue')

            else:
                # Upper triangle: contours only
                x_vals = param_samples[:, j]
                y_vals = param_samples[:, i]

                # 2D KDE contours
                try:
                    xy = np.vstack([x_vals, y_vals])
                    kde_2d = gaussian_kde(xy)

                    # Create grid for contour
                    x_min, x_max = x_vals.min(), x_vals.max()
                    y_min, y_max = y_vals.min(), y_vals.max()

                    # Use log-spaced grid if log_scale
                    if log_scale:
                        x_min_pos = max(x_min, x_vals[x_vals > 0].min() * 0.9) if np.any(x_vals > 0) else x_min
                        x_max_pos = x_max * 1.1 if x_max > 0 else x_max
                        y_min_pos = max(y_min, y_vals[y_vals > 0].min() * 0.9) if np.any(y_vals > 0) else y_min
                        y_max_pos = y_max * 1.1 if y_max > 0 else y_max
                        xx = np.logspace(np.log10(x_min_pos), np.log10(x_max_pos), 100)
                        yy = np.logspace(np.log10(y_min_pos), np.log10(y_max_pos), 100)
                        xx, yy = np.meshgrid(xx, yy)
                    else:
                        xx, yy = np.mgrid[x_min:x_max:100j, y_min:y_max:100j]

                    positions = np.vstack([xx.ravel(), yy.ravel()])
                    zz = kde_2d(positions).reshape(xx.shape)

                    # Compute levels for specified probabilities
                    sorted_z = np.sort(zz.ravel())[::-1]
                    cumsum = np.cumsum(sorted_z)
                    cumsum = cumsum / cumsum[-1]
                    levels = [sorted_z[np.searchsorted(cumsum, level)] for level in contour_levels]

                    # Ensure levels are unique and sorted in ascending order
                    levels = sorted(set(levels))
                    if len(levels) > 1:  # Only plot if we have valid levels
                        # Create filled contours with different opacities
                        # Innermost (highest probability) gets darkest shading
                        n_levels = len(levels)
                        for idx in range(n_levels):
                            level_pair = [levels[idx], levels[idx+1]] if idx < n_levels - 1 else [levels[idx], zz.max()]
                            # Higher probability (inner) = darker alpha
                            alpha = 0.15 + (idx / max(n_levels - 1, 1)) * 0.2
                            ax.contourf(xx, yy, zz, levels=level_pair, colors='red', alpha=alpha)

                        # Add contour lines for clarity
                        ax.contour(xx, yy, zz, levels=levels, colors='darkred', linewidths=1, alpha=0.6)
                except Exception as e:
                    print(f"Warning: Contour failed for {param_names_subset[i]} vs {param_names_subset[j]}: {e}")
                    pass

            # Apply log scale if requested
            if log_scale:
                ax.set_xscale('log')
                if i != j:  # Set y-scale for all off-diagonal
                    ax.set_yscale('log')

            # Format axis ticks to prevent crowding
            if not log_scale and i != j:
                from matplotlib.ticker import MaxNLocator
                ax.xaxis.set_major_locator(MaxNLocator(nbins=4, prune='both'))
                ax.yaxis.set_major_locator(MaxNLocator(nbins=4, prune='both'))

            # Use scientific notation for tick labels
            from matplotlib.ticker import ScalarFormatter
            if i == n_params - 1 or (i == j):  # Bottom row or diagonal
                formatter = ScalarFormatter(useMathText=True)
                formatter.set_scientific(True)
                formatter.set_powerlimits((-2, 2))
                ax.xaxis.set_major_formatter(formatter)
                ax.tick_params(axis='x', labelsize=7)

            if j == 0 and i != j:  # Left column (not diagonal)
                formatter = ScalarFormatter(useMathText=True)
                formatter.set_scientific(True)
                formatter.set_powerlimits((-2, 2))
                ax.yaxis.set_major_formatter(formatter)
                ax.tick_params(axis='y', labelsize=7)

            # Labels
            if i == n_params - 1:
                # Bottom row: x-labels
                units = units_dict.get(param_names_subset[j], '')
                xlabel = f'{param_names_subset[j]}\n({units})' if units else param_names_subset[j]
                ax.set_xlabel(xlabel, fontsize=10, fontweight='bold')
            else:
                ax.set_xticks([])

            if j == 0 and i > 0:
                # Left column: y-labels
                units = units_dict.get(param_names_subset[i], '')
                ylabel = f'{param_names_subset[i]}\n({units})' if units else param_names_subset[i]
                ax.set_ylabel(ylabel, fontsize=10, fontweight='bold')
            else:
                if i != j:  # Don't hide y-ticks on diagonal
                    ax.set_yticks([])

            ax.grid(True, alpha=0.3)

    plt.tight_layout()

    if show:
        plt.show()

    return fig, axes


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
    priors_csv=PRIORS_CSV,
    log_scale=False,
    credible_intervals=[0.95],
    contour_levels=[0.68, 0.95]
)

