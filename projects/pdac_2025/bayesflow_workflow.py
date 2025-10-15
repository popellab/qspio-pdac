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

# Configuration
MODEL_VERSION = 'baseline_pdac'  # Descriptive version name (bump when model/priors/observables change)
MODEL_DESCRIPTION = 'PDAC baseline: 35 params, 9 observables, no therapy'
# PRIORS_CSV = 'projects/pdac_2025/cache/pdac_sbi_priors_testing.csv'
PRIORS_CSV = 'projects/pdac_2025/cache/pdac_sbi_priors_testing_3_params.csv'
# PRIORS_CSV = 'projects/pdac_2025/cache/pdac_sbi_priors_testing_k_C1_growth_only.csv'
TEST_STATS_CSV = 'projects/pdac_2025/cache/PDAC_baseline_no_treatment_test_statistics_24664d08.csv'
MODEL_SCRIPT = 'immune_oncology_model_PDAC'

# Simulation configuration
NUM_TOTAL_SIMULATIONS = 300  # Total simulations desired (will reuse from pool if available)
LOCAL_DEBUG = False  # Set to False to run on HPC
MAX_TASKS = 40  # Maximum number of parallel SLURM array tasks (actual may be less if fewer sims needed)

# Seeds for reproducibility
# NOTE: Parameters are now stored with observables in persistent storage (Parquet files).
# The simulator generates parameters internally and caches them alongside observables,
# ensuring parameter-observable pairing is maintained throughout the entire pipeline.
SIMULATION_SEED = int(time.time()) % (2**31)  # Unique seed per run (for diverse simulations on HPC)
PRIOR_SEED = 2025  # Fixed seed for parameter generation (used by qsp_simulator internally)
CACHE_SAMPLING_SEED = 2025  # Fixed seed for reproducible cache sampling
SPLIT_SEED = 2027  # Fixed seed for reproducible train/val/test splits

# Training configuration
BATCH_SIZE = 32
EPOCHS = 100

BATCHES_PER_EPOCH = int(np.ceil(EPOCHS/BATCH_SIZE))

# Set random seed for prior sampling (fixed for reproducible parameter-observable pairs)
print(f"🎲 Simulation seed: {SIMULATION_SEED} (unique per run, used for HPC job management)")
print(f"🎲 Prior seed: {PRIOR_SEED} (fixed for reproducible parameter sampling)")
print(f"🎲 Cache sampling seed: {CACHE_SAMPLING_SEED} (fixed for reproducible cache sampling)")
print(f"🎲 Split seed: {SPLIT_SEED} (fixed for reproducible train/val/test splits)")
RNG = np.random.default_rng(PRIOR_SEED)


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

    # Filter out samples with NaNs in sim_data
    if filter_nans and 'sim_data' in data:
        sim_data = data['sim_data']
        # Find samples with any NaN in sim_data
        has_nan = np.any(np.isnan(sim_data), axis=1)
        valid_indices = np.where(~has_nan)[0]
        n_filtered = np.sum(has_nan)

        if n_filtered > 0:
            print(f"\n  🔍 Filtering NaN samples:")
            print(f"    Removed {n_filtered}/{len(sim_data)} samples ({100*n_filtered/len(sim_data):.1f}%) with NaNs")
            print(f"    Remaining: {len(valid_indices)} valid samples")

            # Filter all data arrays to keep only valid samples
            filtered_data = {}
            for key, value in data.items():
                if isinstance(value, np.ndarray) and len(value) == len(sim_data):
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


priors_df = pd.read_csv(PRIORS_CSV)
param_names = priors_df['name'].tolist()
dist_types = priors_df['distribution'].tolist()
dist_param1 = priors_df['dist_param1'].values  # For lognormal: μ (log mean)
dist_param2 = priors_df['dist_param2'].values  # For lognormal: σ (log std)
num_params = len(param_names)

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
        Dict with parameter and observable keys:
        - param_names[i]: array of shape (batch_shape,) for each parameter
        - 'sim_data': array of shape (batch_shape, num_observables)
    """
    # Call QSP simulator (generates params internally, checks cache, returns actual pairs used)
    params_np, observables_np = qsp_sim(batch_shape)

    # Build return dictionary with parameter columns + sim_data
    result = {}
    for i, param_name in enumerate(param_names):
        result[param_name] = params_np[:, i]
    result['sim_data'] = observables_np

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
    # .nan_to_num("sim_data", default_value=0.0, return_mask=False)  # Safety net (identity after filtering)
    .rename("sim_data", "inference_conditions")  # BayesFlow 2.0 convention for observables
    .concatenate(param_names, into="inference_variables")  # Combine all parameters
    .log(["inference_variables", "inference_conditions"], p1=True)  # Log transform with +1 offset
)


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
# Using coupling flow (normalizing flow)
# Larger architecture for complex 35-parameter mapping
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

# ============================================================================
# Analyze Parameter-Observable Correlations
# ============================================================================
print("\n📊 Analyzing parameter-observable correlations...")

# Observable names from test statistics CSV
observable_names = [
    'tumor_log_growth_rate_0_60d',
    'cd8_treg_ratio_baseline',
    'm1_m2_ratio_baseline',
    'mdsc_cd8_ratio_baseline',
    'apc_maturation_ratio_baseline',
    'exhausted_cd8_fraction_baseline',
    'til_per_cancercell_baseline',
    'tgfb_concentration_baseline',
    'ccl2_concentration_baseline'
]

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
analyze_correlations(corr_raw, param_names, observable_names, threshold=0.3)

# Apply adapter transformations and plot again
print("\n2️⃣ Log-transformed data (after adapter log(x+1) transform):")
log_training_data = {}
for key, value in training_data.items():
    if isinstance(value, np.ndarray):
        log_training_data[key] = np.log1p(value)  # log(1 + x)
    else:
        log_training_data[key] = value

fig2, ax2, corr_log = plot_correlation_matrix(
    log_training_data,
    param_names=param_names,
    observable_names=observable_names,
    method='pearson',
    figsize=(16, 12),
    show=False
)
analyze_correlations(corr_log, param_names, observable_names, threshold=0.3)

# Try Spearman correlation (better for nonlinear monotonic relationships)
print("\n3️⃣ Spearman correlation (rank-based, captures monotonic relationships):")
fig3, ax3, corr_spearman = plot_correlation_matrix(
    training_data,
    param_names=param_names,
    observable_names=observable_names,
    method='spearman',
    figsize=(16, 12),
    show=False
)
analyze_correlations(corr_spearman, param_names, observable_names, threshold=0.3)

# Early stopping to prevent overfitting
early_stop = keras.callbacks.EarlyStopping(
    monitor='val_loss',
    patience=15,  # More patience for larger network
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

samples = workflow.sample(num_samples=200,conditions=test_data)

bf.diagnostics.recovery(samples,test_data)

# bf.diagnostics.z_score_contraction(samples,test_data)

# bf.diagnostics.calibration_ecdf(samples,test_data,difference=True)

