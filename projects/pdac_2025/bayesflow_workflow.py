#!/usr/bin/env python3
"""
BayesFlow Workflow for PDAC QSP Model

This script implements a BayesFlow-based inference workflow for the PDAC QSP model.
BayesFlow uses amortized neural posterior estimation with summary networks for
handling complex, high-dimensional simulation outputs.

The workflow:
1. Defines prior distribution as a callable function
2. Wraps QSP simulator for BayesFlow API
3. Configures summary and inference neural networks
4. Creates BayesFlow workflow
5. Trains on simulated data
6. Samples from posterior conditioned on observations

Usage:
    python projects/pdac_2025/bayesflow_workflow.py
"""

# IMPORTANT: Set Keras backend to JAX before any Keras imports
import os
os.environ['KERAS_BACKEND'] = 'jax'

import sys
from pathlib import Path
import numpy as np
import torch
import bayesflow as bf
import pandas as pd

# Add project root to path before importing project modules
project_root = Path(__file__).parent.parent.parent
sys.path.insert(0, str(project_root))

from metadata.qsp_simulator import qsp_simulator, get_observed_data

# Configuration
MODEL_VERSION = 'baseline_pdac'  # Descriptive version name (bump when model/priors/observables change)
MODEL_DESCRIPTION = 'PDAC baseline: 35 params, 9 observables, no therapy'
PRIORS_CSV = 'projects/pdac_2025/cache/pdac_sbi_priors.csv'
TEST_STATS_CSV = 'projects/pdac_2025/cache/PDAC_baseline_no_treatment_test_statistics_24664d08.csv'
MODEL_SCRIPT = 'immune_oncology_model_PDAC'

# Simulation configuration
NUM_TOTAL_SIMULATIONS = 2000  # Total simulations desired (will reuse from pool if available)
LOCAL_DEBUG = False  # Set to False to run on HPC
JOBS_PER_CHUNK = 50  # Number of jobs per HPC array task
SEED = 2027  # Random seed for train/val/test split

# Training configuration
BATCH_SIZE = 32
EPOCHS = 100

# Set random seeds for reproducibility
RNG = np.random.default_rng(SEED)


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

# Verify all distributions are lognormal (matching SBI workflow)
if not all(d.strip().lower() == 'lognormal' for d in dist_types):
    raise ValueError("BayesFlow workflow currently only supports lognormal distributions")

# Create QSP simulator
qsp_sim = qsp_simulator(
    test_stats_csv=TEST_STATS_CSV,
    priors_csv=PRIORS_CSV,
    model_script=MODEL_SCRIPT,
    model_version=MODEL_VERSION,
    model_description=MODEL_DESCRIPTION,
    local_debug=LOCAL_DEBUG,
    jobs_per_chunk=JOBS_PER_CHUNK,
    seed=SEED
)

print("="*70)
print("BayesFlow Workflow for PDAC QSP Model")
print("="*70)
print(f"Model Version: {MODEL_VERSION}")
print(f"Description: {MODEL_DESCRIPTION}")
print(f"Total Simulations: {NUM_TOTAL_SIMULATIONS} (will reuse from pool if available)")


# ============================================================================
# 1. Define Prior for BayesFlow (using numpy, matching SBI)
# ============================================================================
def prior_fn(num_simulations):
    """
    Prior function for BayesFlow.

    BayesFlow expects a function that returns a dict with parameter samples.
    Samples from independent lognormal distributions (same as SBI workflow).

    Args:
        num_simulations: Number of parameter sets to sample (batch size)

    Returns:
        Dict with keys param_0, param_1, ... each containing arrays of shape (num_simulations,)
    """
    # Sample from independent lognormal distributions (batched)
    prior_dict = {}
    for i in range(num_params):
        # numpy.random.lognormal(mean, sigma, size) samples batches from lognormal
        # where mean and sigma are the mean and std of the underlying normal
        prior_dict[f"param_{i}"] = RNG.lognormal(
            mean=dist_param1[i],
            sigma=dist_param2[i],
            size=num_simulations
        )

    return prior_dict


# sample = prior_fn(NUM_SIMULATIONS)


# ============================================================================
# 2. Wrap QSP Simulator for BayesFlow
# ============================================================================
def bayesflow_simulator(batch_shape, **kwargs):
    """
    Simulator wrapper for BayesFlow (batched).

    Args:
        batch_shape: Batch shape (number of simulations) passed by BayesFlow
        **kwargs: Keyword arguments containing parameter samples from prior_fn().
                 Each key param_0, param_1, ... contains array of shape (batch_shape,)

    Returns:
        Dict with 'sim_data' key containing simulation outputs (test statistics)
        Shape: (batch_shape, num_test_stats)
        BayesFlow 2.0 convention: use 'sim_data' which will be renamed to 'inference_conditions'
    """
    # Extract parameters and stack into batch tensor
    # Each kwargs[f"param_{i}"] has shape (batch_shape,)
    # We want theta with shape (batch_shape, num_params)
    param_values = [kwargs[f"param_{i}"] for i in range(num_params)]
    theta = torch.tensor(param_values, dtype=torch.float32).T  # Transpose to (batch_shape, num_params)

    # Run QSP simulation in batch
    x = qsp_sim(theta)

    # Convert to numpy and return as dict
    # x has shape (batch_shape, num_test_stats)
    return {"sim_data": x.numpy()}

# bayesflow_simulator(NUM_SIMULATIONS, **sample)

# Create BayesFlow simulator
simulator = bf.simulators.SequentialSimulator([
    bf.simulators.LambdaSimulator(prior_fn,is_batched=True),
    bf.simulators.LambdaSimulator(bayesflow_simulator,is_batched=True),
])

# simulator.sample(NUM_SIMULATIONS)

# ============================================================================
# 3. Configure Data Adapter
# ============================================================================
# Adapter transforms data between simulator output and neural network input
# BayesFlow 2.0 uses specific naming conventions:
# - summary_variables: data to be summarized by summary network
# - inference_variables: parameters to infer
param_keys = [f"param_{i}" for i in range(num_params)]

adapter = (
    bf.adapters.Adapter()
    .convert_dtype("float64", "float32")  # Convert to float32 for neural nets
    .nan_to_num("sim_data", default_value=0.0, return_mask=False)  # Safety net (identity after filtering)
    .rename("sim_data", "inference_conditions")  # BayesFlow 2.0 convention for observables
    .concatenate(param_keys, into="inference_variables")  # Combine all parameters
    .log(["inference_variables", "inference_conditions"], p1=True)  # Log transform with +1 offset
    .standardize(["inference_variables", "inference_conditions"])  # Standardize to zero mean, unit variance
)


# ============================================================================
# 4. Define Neural Networks
# ============================================================================

# Summary network: extracts informative features from observables
# Helps when observables are low-dimensional relative to parameters
summary_net = bf.networks.DenseSummary(
    dense_kwargs={"units": [128, 128, 64], "activation": "relu"},
    output_dim=32  # Compress to 32 summary features
)

# Inference network: learns posterior p(theta|x)
# Using coupling flow (normalizing flow)
# Larger architecture for complex 35-parameter mapping
inference_net = bf.networks.CouplingFlow(
    num_params=num_params,  # Number of parameters to infer
    num_coupling_layers=8,  # Increased for more expressive capacity
    coupling_design="affine",
    permutation="learnable",
    dense_kwargs={"units": [128, 128, 128]}  # Larger hidden layers with 3 layers
)


# ============================================================================
# 5. Create BayesFlow Workflow
# ============================================================================
workflow = bf.BasicWorkflow(
    simulator=simulator,
    adapter=adapter,
    summary_network=summary_net,  # Add summary network to extract features
    inference_network=inference_net
)

print(f"\nWorkflow created:")
print(f"  Parameters: {num_params}")
print(f"  Summary network: DenseNet → 32 features (128→128→64)")
print(f"  Inference network: CouplingFlow (8 layers, 128x128x128 hidden units)")
print(f"  Adapter: NaN→0 + log(x+1) + standardize")
print(f"  Early stopping: patience=15 epochs")


# ============================================================================
# 6. Train Workflow
# ============================================================================
print(f"\n{'='*70}")
print(f"Training Phase")
print(f"{'='*70}")
print(f"  Requesting {NUM_TOTAL_SIMULATIONS} simulations...")
print(f"  (Will reuse from simulation pool if available)")

# Set random seeds for reproducibility
RNG = np.random.default_rng(SEED)
# Generate training data (may reuse from pool)
print("  Simulating data...")
sims_and_params = workflow.simulate(NUM_TOTAL_SIMULATIONS)

training_data, validation_data, test_data = split_simulations(
    sims_and_params,
    val_fraction=0.1,
    test_fraction=0.1,
    seed=SEED
)
print(f"\n  Training: {len(training_data[list(training_data.keys())[0]])} samples")
print(f"  Validation: {len(validation_data[list(validation_data.keys())[0]])} samples")
print(f"  Test: {len(test_data[list(test_data.keys())[0]])} samples")

# Debug: Check for NaNs in split data (before adapter processes it)
print("\n  🔍 Data Quality Checks (After Split, Before Adapter):")
for split_name, split_data in [("Training", training_data), ("Validation", validation_data)]:
    print(f"  {split_name}:")
    # Check sim_data specifically (observables)
    if 'sim_data' in split_data:
        value = split_data['sim_data']
        n_nan = np.isnan(value).sum()
        n_inf = np.isinf(value).sum()
        total_elements = value.size
        print(f"    sim_data: NaNs={n_nan}/{total_elements} ({100*n_nan/total_elements:.1f}%), "
              f"Infs={n_inf}, min={np.nanmin(value):.2e}, max={np.nanmax(value):.2e}")

    # Check parameter ranges
    param_values = [split_data[f'param_{i}'] for i in range(num_params) if f'param_{i}' in split_data]
    if param_values:
        all_params = np.concatenate([p.reshape(-1) for p in param_values])
        print(f"    parameters: min={np.min(all_params):.2e}, max={np.max(all_params):.2e}")

print(f"\n  Training for {EPOCHS} epochs (batch size: {BATCH_SIZE})...")

# Add callbacks for better training
import keras

# Early stopping to prevent overfitting
early_stop = keras.callbacks.EarlyStopping(
    monitor='val_loss',
    patience=15,  # More patience for larger network
    restore_best_weights=True,
    verbose=1
)

# Reduce learning rate when validation loss plateaus
reduce_lr = keras.callbacks.ReduceLROnPlateau(
    monitor='val_loss',
    factor=0.5,  # Reduce LR by half
    patience=5,  # After 5 epochs without improvement
    min_lr=1e-6,
    verbose=1
)

# Train the workflow with custom optimizer
# Lower initial learning rate for stability
workflow.compile(optimizer=keras.optimizers.Adam(learning_rate=5e-4))

history = workflow.fit_offline(
    data=training_data,
    epochs=EPOCHS,
    batch_size=BATCH_SIZE,
    validation_data=validation_data,
    callbacks=[early_stop, reduce_lr],
    verbose=1
)

print(f"\n  ✅ Training complete!")

# Debug: Analyze training history
print("\n  📊 Training Summary:")
if hasattr(history, 'history'):
    hist_dict = history.history
    print(f"    Final training loss: {hist_dict['loss'][-1]:.4f}")
    if 'val_loss' in hist_dict:
        print(f"    Final validation loss: {hist_dict['val_loss'][-1]:.4f}")
        print(f"    Best validation loss: {min(hist_dict['val_loss']):.4f} (epoch {np.argmin(hist_dict['val_loss']) + 1})")

        # Check if validation loss is increasing
        val_losses = hist_dict['val_loss']
        if len(val_losses) > 10:
            early_val = np.mean(val_losses[:10])
            late_val = np.mean(val_losses[-10:])
            print(f"    Validation loss trend: {early_val:.4f} (early) → {late_val:.4f} (late)")
            if late_val > early_val * 1.2:
                print(f"    ⚠️  WARNING: Validation loss increased by {((late_val/early_val - 1) * 100):.1f}%")
                print(f"    ⚠️  This suggests overfitting or data quality issues")

f = bf.diagnostics.loss(history)

# # ============================================================================
# # 7. Generate Posterior Samples
# # ============================================================================
# print(f"\n{'='*70}")
# print(f"Posterior Sampling")
# print(f"{'='*70}")

# # Extract observed data
# x_o = get_observed_data(TEST_STATS_CSV)
# print(f"  Observed data (x_o): {x_o.shape}")

# # Prepare conditions for BayesFlow
# # BayesFlow 2.0: use 'summary_variables' key (matching adapter output)
# conditions = {"summary_variables": x_o.numpy()[None, :]}  # Add batch dimension

# # Sample from posterior
# print(f"  Sampling from posterior (1000 samples)...")
# posterior_samples_dict = workflow.sample(
#     conditions=conditions,
#     num_samples=1000
# )

# # Extract parameter samples
# posterior_samples = np.stack([
#     posterior_samples_dict[f"param_{i}"]
#     for i in range(num_params)
# ], axis=-1)

# print(f"  ✅ Generated {posterior_samples.shape[0]} posterior samples")
# print(f"  Sample shape: {posterior_samples.shape}")


# # ============================================================================
# # 8. Visualization
# # ============================================================================
# print(f"\n{'='*70}")
# print(f"Visualization")
# print(f"{'='*70}")

# import matplotlib.pyplot as plt

# # Plot training loss
# fig, ax = plt.subplots(1, 1, figsize=(10, 4))
# ax.plot(history.history['loss'], label='Training Loss')
# if 'val_loss' in history.history:
#     ax.plot(history.history['val_loss'], label='Validation Loss')
# ax.set_xlabel('Epoch')
# ax.set_ylabel('Loss')
# ax.set_title('BayesFlow Training Loss')
# ax.legend()
# ax.grid(True, alpha=0.3)
# plt.tight_layout()
# plt.savefig('bayesflow_training_loss.png', dpi=150)
# print(f"  ✅ Saved training loss plot: bayesflow_training_loss.png")

# # Plot posterior samples (pairplot for first 4 parameters)
# try:
#     from sbi.analysis import pairplot

#     # Convert to torch tensor for pairplot
#     samples_torch = torch.tensor(posterior_samples[:, :4], dtype=torch.float32)

#     _ = pairplot(
#         samples_torch,
#         figsize=(8, 8),
#         diag=["hist"],
#         upper=["scatter", "contour"],
#     )
#     plt.savefig('bayesflow_posterior_pairplot.png', dpi=150)
#     print(f"  ✅ Saved posterior pairplot: bayesflow_posterior_pairplot.png")
# except Exception as e:
#     print(f"  ⚠️  Could not create pairplot: {e}")

# print(f"\n{'='*70}")
# print(f"BayesFlow workflow complete!")
# print(f"{'='*70}")
